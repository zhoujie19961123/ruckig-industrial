# ruckig-industrial 使用指南

本指南说明如何在 C++ 与嵌入式 RTOS 项目中集成并使用纯离线版 `ruckig-industrial`。精简总览请见 [README.md](../README.md)，工业级加固明细、A/B 基准与部署红线请见 [INDUSTRIAL_DETAILS.md](INDUSTRIAL_DETAILS.md)。

## 1. CMake 集成

仓库采用纯离线静态库默认配置：`PUBLIC cxx_std_17`、`BUILD_SHARED_LIBS=OFF`、`POSITION_INDEPENDENT_CODE=ON`（兼容链接进下游 `.so`），零第三方运行时依赖。

### 1.1 作为子目录引入（推荐）

作为非顶层子目录引入时，`CMakeLists.txt` 会通过 `RUCKIG_IS_TOP_LEVEL` 自动将 `BUILD_TESTS` 与 `BUILD_EXAMPLES` 默认置 `OFF` 并跳过 `include(CPack)`，零污染宿主工程的 target、CTest 与打包配置。

```cmake
add_subdirectory(third_party/ruckig)
target_link_libraries(my_controller PRIVATE ruckig::ruckig)
```

### 1.2 安装后通过 `find_package` 引入

```bash
cmake -B build_static -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTS=OFF -DBUILD_EXAMPLES=OFF
cmake --build build_static -j2
cmake --install build_static --prefix /opt/ruckig
```

```cmake
find_package(ruckig REQUIRED)
target_link_libraries(my_controller PRIVATE ruckig::ruckig)
```

### 1.3 常用性能开关

```bash
# 工业高性能预设（LTO + -fno-math-errno + -march=native + 关闭内部计时）
cmake -B build_fast -DCMAKE_BUILD_TYPE=Release \
  -DRUCKIG_ENABLE_LTO=ON -DRUCKIG_ENABLE_FAST_MATH_ERRNO=ON \
  -DRUCKIG_ENABLE_NATIVE=ON -DRUCKIG_ENABLE_TIMING=OFF
```

如需动态库，显式传入 `-DBUILD_SHARED_LIBS=ON`。

## 2. C++ 核心用法

### 2.1 固定维 `Ruckig<N>` 与动态维 `Ruckig<DynamicDOFs>`

- **固定维 `Ruckig<6>`**：编译期定长，适合低自由度（`N <= 8`）与需要极低间接寻址开销的场景；注意 `Ruckig<14>` 及以上在栈上构造会占用较大线程栈（详见 [INDUSTRIAL_DETAILS.md](INDUSTRIAL_DETAILS.md#52-部署注意事项)）。
- **动态维 `Ruckig<DynamicDOFs>`**：运行时传入自由度 `dofs`，构造期一次性预分配，稳态求解/采样热路径严格 **0 堆分配**，且栈占用极小（64 轴构造栈峰值仅 `2,192 B`）。注意：`DynamicDOFs` 的可选字段（如 `min_velocity` / `min_acceleration` / `per_dof_*`）从 `std::nullopt` 首次启用时会在内部拷贝中触发一次堆分配（实测首启各字段 `1 alloc`，稳态复用 `0 alloc`）；硬实时循环建议使用固定维 `Ruckig<N>`，或在初始化阶段预先激活全部可选字段。

### 2.2 在线控制环：`update()` + 显式零比对 `advance()` + 脏轴复用

- 首次规划或目标/约束发生变更时调用 `update(input, output)`：内部通过原地脏轴缓存（`Step 1 + Step 2`）自动复用未变化轴的计算结果。
- 确定目标与约束未变更的周期直接调用 `advance(output)`：跳过 `input != current_input` 全字段比对与维度数组检查，同时维护零漂移定步长计数、`did_section_change` 与 `pass_to_input` 状态兼容（随时可切回 `update()`）。
- `Discrete` 模式下若运行时修改了 `otg.delta_time`，必须显式调用 `otg.reset()` 清空状态并按新周期重离散化。

```cpp
#include <ruckig/ruckig.hpp>

using namespace ruckig;

Ruckig<DynamicDOFs> otg(6, 0.001);
InputParameter<DynamicDOFs> input(6);
OutputParameter<DynamicDOFs> output(6);

// ... 填充 current_* / target_* / max_* 参数 ...
if (!otg.validate_input<false>(input)) {
    return; // 输入非法（无异常校验）
}

Result res = otg.update(input, output);
output.pass_to_input(input);

while (res == Result::Working) {
    if (target_changed) {
        input.target_position[2] = new_q2; // 仅改单轴 → 自动复用其余 5 轴
        res = otg.update(input, output);
    } else {
        res = otg.advance(output); // 目标未变 → 零比对快速推进
    }
    output.pass_to_input(input);
}
```

完整可编译示例见 [17_industrial_realtime.cpp](../examples/17_industrial_realtime.cpp)。

### 2.3 离线规划与零分配采样

```cpp
Ruckig<DynamicDOFs> otg(6);
Trajectory<DynamicDOFs> traj(6);
if (otg.calculate(input, traj) == Result::Working) {
    const double t_mid = 0.5 * traj.get_duration();
    // 裸指针零分配采样（适用于实时线程）
    std::vector<double> p(6), v(6), a(6);
    traj.at_time(t_mid, p.data(), v.data(), a.data(), 6);

    // 批量采样（std::vector 签名）
    const std::vector<double> times = {0.0, t_mid, traj.get_duration()};
    std::vector<std::vector<double>> poss(3, std::vector<double>(6));
    std::vector<std::vector<double>> vels(3, std::vector<double>(6));
    std::vector<std::vector<double>> accs(3, std::vector<double>(6));
    traj.at_times(times, poss, vels, accs);
}
```

### 2.4 嵌入式 / RTOS 无异常模式（`-fno-exceptions -fno-rtti`）

可直接禁用异常与 RTTI，并通过 `-DRUCKIG_ENABLE_TIMING=0` 去除 `<chrono>` 依赖与两次 `steady_clock::now()` 调用（`ruckig.hpp` 已移除未用的 `<iostream>`）。注意 Step 1 最深调用链约 `~3.28 KiB`（其中 `Block::pair_count5_intervals` 单帧 `1,904 B`），在 `4–8 KiB` 小任务栈 MCU 上建议将 `Ruckig<N>` 静态/BSS 预分配：

```bash
g++ -std=c++17 -O2 -fno-exceptions -fno-rtti -DRUCKIG_ENABLE_TIMING=0 \
  -Iinclude src/ruckig/brake.cpp \
  src/ruckig/position_first_step1.cpp src/ruckig/position_first_step2.cpp \
  src/ruckig/position_second_step1.cpp src/ruckig/position_second_step2.cpp \
  src/ruckig/position_third_step1.cpp src/ruckig/position_third_step2.cpp \
  src/ruckig/velocity_second_step1.cpp src/ruckig/velocity_second_step2.cpp \
  src/ruckig/velocity_third_step1.cpp src/ruckig/velocity_third_step2.cpp \
  examples/17_industrial_realtime.cpp -o industrial_demo
```

## 3. `examples/` 示例索引

| 编号 | 文件 | 说明 |
| :--- | :--- | :--- |
| `01` | `01_position.cpp` | 基础位置控制在线闭环 |
| `02` | `02_position_offline.cpp` | 离线计算与单时刻采样、位置极值查询 |
| `05` | `05_velocity.cpp` | 速度控制接口 |
| `06` | `06_stop.cpp` | 安全急停轨迹生成 |
| `07` | `07_minimum_duration.cpp` | 指定最小时长同步规划 |
| `11` | `11_eigen_vector_type.cpp` | `Eigen` 向量类型接入（需系统存在 `Eigen3`） |
| `12` | `12_custom_vector_type.cpp` | 自定义固定向量类型接入 |
| `17` | `17_industrial_realtime.cpp` | `DynamicDOFs`、无异常校验、`advance()`、脏轴复用、裸指针 `at_time()` 与 `at_times()` |
