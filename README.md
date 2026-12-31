# ruckig-industrial

极简纯离线 C++17/C++20 实时加加速度受限（Jerk-limited）多轴时间同步轨迹规划核心库（`1–64 DoF`，`10 Hz–10 kHz`）。零第三方运行时依赖，热路径零堆分配。

仓库：`https://github.com/zhoujie19961123/ruckig-industrial` · [使用指南](doc/USAGE.md) · [详细说明与基准](doc/INDUSTRIAL_DETAILS.md)

## 核心特性

- **多轴严格时间同步**：支持 `Time` / `Phase` / `TimeIfNecessary` / `None` 策略与 `Continuous` / `Discrete` 离散化，恒频模式内置定步长计数消除长程累加漂移。
- **工业级数值鲁棒性**：按轴自动进行 `(S, tau)` 2 的幂次归一化与尺度无关求根；Step 2 全部 18 处 `std::sqrt` 加域守卫使 `FE_INVALID` 归零（天机 14 轴 4 份真实 CSV `4,563 → 0`）；`t_min > 7.6e3` 早退止血 WCET；事务暂存保证计算失败绝不污染活动轨迹。
- **高性能热路径**：支持原地零膨胀脏轴增量 `Step 1 + Step 2` 复用（冷热输出 `diff == 0.0`）、显式零比对推进接口 `Ruckig::advance(output)`、零分配裸指针 `Trajectory::at_time(time, p, v, a, len)`。
- **嵌入式与 RTOS 友好**：默认静态库（C++17，无云端/网络依赖）；支持 `-fno-exceptions -fno-rtti`（`Ruckig<N>` 与 `Ruckig<0>`，`TIMING=0` 时零 `<chrono>`/`<iostream>` 依赖）；`15/15` 头文件独立自包含；C++20 `operator==` 完备、`uint64_t` 步数计数防 32 位回绕；全严格告警清零。
- **多自由度与容器兼容**：同时支持固定维 `Ruckig<DOFs>` 与动态维 `Ruckig<DynamicDOFs>`，兼容 `Eigen` 及无 `.size()` 的自定义固定向量类型。

## 快速构建

默认配置：`PUBLIC cxx_std_17`、`BUILD_SHARED_LIBS=OFF`、`POSITION_INDEPENDENT_CODE=ON`（兼容链接进下游 `.so`）。

```bash
# 默认静态构建（C++17，含全部示例与单元测试）
cmake -B build_static -DCMAKE_BUILD_TYPE=Release -DBUILD_BENCHMARK=ON
cmake --build build_static -j2 && ctest --test-dir build_static --output-on-failure

# 工业高性能预设（LTO + -fno-math-errno + -march=native + 关闭计时）
cmake -B build_fast -DCMAKE_BUILD_TYPE=Release -DBUILD_BENCHMARK=ON \
  -DRUCKIG_ENABLE_LTO=ON -DRUCKIG_ENABLE_FAST_MATH_ERRNO=ON \
  -DRUCKIG_ENABLE_NATIVE=ON -DRUCKIG_ENABLE_TIMING=OFF
cmake --build build_fast -j2
```

如需动态库，显式传入 `-DBUILD_SHARED_LIBS=ON`。

| CMake 选项 | 默认值 | 说明 |
| :--- | :---: | :--- |
| `BUILD_SHARED_LIBS` | `OFF` | 默认静态库，避免跨 `.so` PLT 开销并便于 LTO |
| `RUCKIG_ENABLE_TIMING` | `ON` | 设为 `OFF` 跳过 `steady_clock::now()`，置 `calculation_duration = 0.0` |
| `RUCKIG_ENABLE_LTO` | `OFF` | 安全启用 IPO/LTO |
| `RUCKIG_ENABLE_FAST_MATH_ERRNO` | `OFF` | GCC/Clang 下启用 `-fno-math-errno` |
| `RUCKIG_ENABLE_NATIVE` | `OFF` | GCC/Clang 下启用 `-march=native` |

## 快速上手

CMake 中只需链接 `ruckig::ruckig`（`add_subdirectory` 或 `find_package(ruckig REQUIRED)`）：

```cpp
#include <ruckig/ruckig.hpp>

using namespace ruckig;

Ruckig<6> otg(0.001);               // 6 轴，1 kHz
InputParameter<6> input;
OutputParameter<6> output;
// ... 设置 current_*、target_*、max_* ...

if (otg.validate_input<false>(input)) {
    Result res = otg.update(input, output);
    output.pass_to_input(input);
    while (res == Result::Working) {
        if (target_changed) {
            input.target_position[2] = 0.85; // 仅改单轴 → 自动复用其余 5 轴
            res = otg.update(input, output);
        } else {
            res = otg.advance(output);       // 目标未变 → 零比对快速推进
        }
        output.pass_to_input(input);
    }
}
```

完整可运行示例：[17_industrial_realtime.cpp](examples/17_industrial_realtime.cpp)，更多 C++/RTOS 用法与 `examples/` 索引见 [doc/USAGE.md](doc/USAGE.md)。

## 性能与多轴扩展实测

### 1. 多轴体积与单核延迟（`8 kHz = 125 µs` 预算）

| DOFs | `sizeof(Ruckig<N>)` | 栈上构造峰值 (基线) | `Dyn p50 / p99` (`-mfma`, µs) | `Dyn p50 / p99` (`-mno-fma`, µs) |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 3,032 B | 4,224 B | 0.23 / 1.39 | 0.24 / 1.58 |
| 6 | 16,656 B | 20,752 B | 2.18 / 4.50 | 2.44 / 5.11 |
| 14 | 38,264 B | 47,216 B | 5.42 / 9.06 | 7.37 / 11.91 |
| 29 | 75,184 B | 96,800 B | 11.47 / 17.41 | 15.92 / 22.89 |
| 32 | 86,880 B | 106,720 B | 12.31 / 17.64 | 17.68 / 24.74 |
| 64 | 165,376 B | 212,512 B | — | — |

注：`DynamicDOFs(64)` 构造栈峰值仅 `2,192 B`；`0..64 DoF` 热路径均零堆分配，`Ruckig<14>` 稳落 `48 KiB` L1d。

### 2. 工业级优化 A/B 实测汇总（Zen 5 9950X，`taskset -c 0`，基线 `f85113a`）

单核单次全新 3 阶求解受硬件 `cbrt`/`acos` 下界制约（`14D` 理想 8 路吞吐下界 `970 ns`），无法单核全新求解达成 `100x`；大幅收益来自脏轴增量复用、无重算 `advance()`、WCET 早退与构建期优化：

| 场景 | 代表实测结果 | 加速比 / 收益 |
| :--- | :--- | :--- |
| 全新求解 `calculate()`（工业预设 vs 旧默认） | `Fix1`: `761 → 621 ns`、`Fix6`: `5,290 → 4,619 ns`、`14D`: `12,894 → 11,411 ns`（`Dyn14`: `13,115 → 11,432 ns`）、`Dyn32`: `30,247 → 26,851 ns` | **`1.13x – 1.23x`**（`FE_INVALID` 全清零） |
| 天机 14 轴 `marvin_hw`（21,377 次帧间转移 `avg_med`） | `21,138 → 19,583 ns`（同构基线 vs 工业预设） | **`1.08x`**（`avg_min 1.11x`，`FE_INVALID: 1,426 → 0`） |
| 无重算 `advance()`（`TIMING=0` vs 基线 `update()`） | `Fix1`: `5.12 ns`、`Fix6`: `15.93 ns`、`Dyn14`: `35.37 ns`、`Dyn32`: `75.65 ns` | **`5.51x – 11.04x`**（`diff = 0.0`） |
| 脏轴增量复用（工业预设，`diff = 0.0`） | `14D` `k=0/1/2`: `342 / 1,624 / 2,645 ns`；`32D` `k=0/1/2`: `799 / 2,357 / 3,548 ns` | `14D`: **`33.4x / 7.2x / 4.5x`**；`32D`: **`33.6x / 11.5x / 7.7x`**（全轴变纯比对 `< 0.7%`） |
| WCET 早退（`real_repro07_all_dofs`, `ret=-101`） | `6D`: `56.72 → 7.79 µs`、`14D`: `132.23 → 7.84 µs`、`32D`: `305.51 → 7.82 µs` | **`7.28x / 16.9x / 39.1x`** |

## 实测曲线展示

### 多轴（1–64 DoF）与全频段（10 Hz–10 kHz）泛化

覆盖 `1–32 DoF` 47 组机器人形态（百万拍以上、`19` 档频率、`10 kHz / 1000 s` 零漂移）及 `64 DoF` 对抗 Fuzz，全程零违例、零 `FE_INVALID`。

![多轴扩展性延迟、19 档控制频率精度与 10 kHz 长程零漂移](doc/multi_dof_scaling_and_rates.png)

![6 轴在线重规划、8 轴跨 5 数量级异构同步与 29 轴人形含刹车同步的位置、速度、加速度与加加速度曲线](doc/multi_dof_trajectories_demo.png)

上图为 `4 × 3` 全四阶曲线（Position / Velocity / Acceleration / Jerk）：**6 DoF** `1 kHz` 在线重规划 `C²` 连续（`sync_err = 2.22e-16 s`）；**8 DoF** `500 Hz` 跨 5 数量级异构同步（`sync_err = 4.44e-16 s`）；**29 DoF** `1 kHz` 人形全身超限触发 `BrakeProfile` 平滑拉回并同拍归零（`sync_err = 2.22e-16 s`）。

### 天机 Marvin M6 14 轴真实 IK 数据（200 Hz / 4 份 CSV / 21,378 帧，21,377 次帧间转移）

![天机 14 轴真实数据平滑效果](doc/tianji_14dof_smoothing.png)

![14 轴多轴时间同步与峰值加加速度对比](doc/tianji_14dof_sync_and_limits.png)

![14 轴在线实时性能与同步误差统计](doc/tianji_14dof_latency_and_sync_err.png)

## 质量验证与部署注意

- **全量门禁与 10 智能体工业硬化**：已完成两轮红队/10 智能体全面 Review 修复（10 项公开 API 可达 P1 缺陷及多项 P2 工业硬化，覆盖 `time_acc0_two_step` 裸 `sqrt`、`DofStep1Key` padding UB、连乘下溢 div-by-zero、`quiet_NaN` `vmaxsd`、二阶/速度 `inf/inf`、`brake` 缩放与 `NaN`-proof `!(x <= 7.6e3)`、Step2 `tf` 上界/单侧门控/`eval_cruise` 放开 `±inf`、`position_second_step1` `p_slow`、`0.5*a*(a/j)`、`is_dof_strictly_zero_limited`、`BrakeProfile` 槽位清零、C++20 `operator==`、`CMAKE_SYSTEM_PROCESSOR`、CI `apt-get -y` 与示例加固）；`6/6` 套 `test-target 1000000` 全部 **`29/29` 用例、`5,522,751 / 5,522,751` 断言通过**（`0` 实质告警）；`15/15` 头文件自包含、`add_subdirectory` 隔离、`SHARED` 安装消费与 `7/7` 非 Eigen 示例全过；波次 3 复测实现 `0–3 DoF`/`59,223` `1D` **`FE_INVALID: 31+5 → 0`**、`2,825` 门控轰炸 **`fpe_hits: 101 → 0`** 与 `1e33→2e33` `-111` 断崖清零、`BRAKE fpe: 7 → 0`、`5`-profile 双阻塞 `372/0`、`4–14 DoF` **`staleBrk: 3,782/37,101 → 0`**、天机 4 CSV `3/3` 可行集 `100%`、`16–64 DoF` 零失败、`16T TSan 0 data race`、`-fno-exceptions` 稳态 `0` 堆分配。
- **硬实时 `DynamicDOFs` 提示**：`DynamicDOFs` 可选字段（`min_velocity`/`min_acceleration`/`per_dof_*`）首次启用会产生堆分配，硬实时循环建议用固定维 `Ruckig<N>` 或初始化期预激活；详细部署与 RTOS 栈深说明见 [doc/USAGE.md](doc/USAGE.md) 与 [doc/INDUSTRIAL_DETAILS.md](doc/INDUSTRIAL_DETAILS.md)。
- **上游输入钳位与外层保护**：送入 Ruckig 前请对 QP/MPC 残差做严格限幅钳位（否则返回 `-100`）；关节位置软限位与手腕差速耦合由上游安全滤波器处理。
- **嵌入式线程栈选型**：计入约 `9 KiB` 求解栈深，`32 KiB` 栈限 `N <= 8`、`64 KiB` 栈 `N >= 16` 及 `128 KiB` 栈 `N >= 32` 建议使用堆/静态预分配或 `DynamicDOFs`。
- **周期切换契约**：`Discrete` 模式下修改 `delta_time` 后须显式调用 `reset()`；逐拍变步长/抖动闭环请用 `Continuous`。
- **硬实时控制环建议**：使用默认静态无异常核心接口，按需开启 `-DRUCKIG_ENABLE_TIMING=OFF`、`-fno-exceptions -fno-rtti` 与 `advance()`；`4–8 kHz` 部署建议配合 CPU 核隔离与 `SCHED_FIFO`。

## 许可证

基于 MIT 许可证开源，完整版权声明见 [LICENSE](LICENSE)。
