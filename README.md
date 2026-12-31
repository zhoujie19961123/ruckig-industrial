# ruckig-industrial

面向工业与通用机器人（`1–64 DoF`，含 `DynamicDOFs(0)` 零轴安全边界）与 `10 Hz–10 kHz` 全频段控制的实时加加速度受限（Jerk-limited）多轴时间同步轨迹规划库，基于 C++17/C++20 实现，热路径零堆分配。

仓库地址：`https://github.com/zhoujie19961123/ruckig-industrial`

## 核心特性

- **多轴严格时间同步**：支持 `Time`、`Phase`、`TimeIfNecessary`、`None` 多种同步策略与 `Continuous` / `Discrete` 时长离散化。
- **实时与安全设计**：求解与采样热路径零动态内存分配；事务暂存（`work_profiles` / `commit_trajectory` 与 Cloud `staged_traj`），计算失败时绝不污染已生效轨迹或重置 `output.time`（且错误返回时清零 `output.did_section_change`）。
- **多自由度与容器兼容**：支持固定维 `Ruckig<DOFs>` 与动态维 `Ruckig<DynamicDOFs>`（含 `DynamicDOFs(0)` 零轴安全边界）；通过纯 C++17 SFINAE（含 `detail::has_size` 与 `join<DOFs>`）兼容无 `.size()` 的自定义固定向量类型（包括 `to_string()` 与 `RuckigThrow`）及 `Eigen` 向量。
- **工业级数值鲁棒性与语言封装加固**：
  - 按自由度自动进行 2 的幂次空间/时间 `(S, tau)` 归一化与特征时间尺度预缩放（`ScaleFactors` 指数差缩放与 `scale_limit_safe` 有限封顶，覆盖次正规微位移 `1e-308`、微米/千米极端量纲、大偏置坐标及静止饱和轴残余噪声）；
  - 对 `VelocityThirdOrderStep2` / `PositionSecondOrderStep2` 的大时长 `tf` 分支实施分子有理化，消除灾难性相消；
  - `solve_quart_monic` / `solve_cubic` 升级尺度无关求根（纯 `abs` 常规 O(1) 快路径 + `frexp/ldexp` 非 O(1) 缩放），避免小尺度根丢失与 `d=1e-24` 噪声假根；
  - 修复 `PositionThirdOrderStep1` 的 `ACC0/ACC1` 边界恢复（补齐 `t_max_acc1`、`t=0`/`t_max_acc0`）及 `-mfma` 下 `has_dup_time_dir` 方向判重；
  - 统一 `Block::deduplicate_even_profiles` 零分配去重与基于组内特征时间尺度的 `dedup_time_tol`/`profile_time_scale`（移除硬编码 `1.0` 下限），修复 `calculate_block(2)/(4)` 容差与排序，保留 pair-cancel 与 `3+1` 奇校验失败关闭契约；
  - 修复 `BrakeProfile::acceleration_brake` 中 `dt1` 与 `velocity_brake` 中 `dt_v` 越界保护、`synchronize()` 零轴防御、`Ruckig::update()` 定步长 `time_step_count * delta_time` 零漂移计数（消除 `8/10 kHz` 长程累加漂移）及外部改写 `output.time` 非有限值守卫；
  - 修复 `Phase` 同步共线有效限值收紧与轴排列不变性、`profile.hpp` 大限值精度吞没、`Trajectory::state_to_integrate_from` 长期保持阶段漂移、`Profile::get_first_state_at_position` 分段单调求根及 `calculator_cloud.hpp` `t_sum`/`cumulative_times.back()` 校验；
  - **Step 2 `FE_INVALID` 归零**：`position_third_step2.cpp` 全部 18 处 `std::sqrt` 加入尺度感知域守卫，Newton 步补 `std::isfinite`/域钳位/`t_init` 回退并清除零调用死代码 `time_none_smooth`；天机 14 轴 4 份真实 CSV 合计 `4,563 → 0` 次，120k 随机启用 `feenableexcept(FE_INVALID)` 陷阱实测 `0` 触发/`0` `SIGFPE`；
  - **WCET 炸弹早退**：`solve_step1` 后立即判定 `blocks[dof].t_min > 7.6e3` 早退返回 `-101`（与 `p.brake.duration > 7.6e3` 契约一致），`real_repro07_all_dofs` 止血 `6D: 56.72→7.79 µs (7.28x)`、`14D: 132.23→7.84 µs (16.9x)`、`32D: 305.51→7.82 µs (39.1x)`；
  - **零膨胀原地脏轴增量 `Step 1 + Step 2` 复用**：`DofStep1Key` 经 `std::memcmp` 比特级精确比对并原地复用 `work_profiles`（零 `cached_s2_profile` 冗余数组，`sizeof(Ruckig<14>)=38,264 B` 稳落 `48 KiB` L1d，`sizeof(Ruckig<32>)=86,880 B`），全轴变更纯比对开销仅 `-0.5% ~ +0.7%`，冷热输出 `diff == 0.0`；
  - **显式零比对推进接口 `advance()` & 无状态零分配采样**：保持 `update()` 兼容，新增 `Ruckig::advance(output)`（跳过 `input != current_input` 与维度比对，复用段提示与定步长计数）、裸指针零分配 `Trajectory::at_time(time, p, v, a, len)` 及统一 `std::vector` 签名 `at_times`（消除 `WITH_CLOUD_CLIENT` API 分裂）；
  - **`-fno-exceptions -fno-rtti` RTOS 适配与门禁清零**：`error.hpp` 定义 `RUCKIG_HAS_EXCEPTIONS` 打通无异常 `Ruckig<N>` 与 `Ruckig<0>`（`WITH_CLOUD_CLIENT=ON` 显式 `#error` 提示需异常支持）；`16/16` 头文件全部自包含（补齐 `output_parameter.hpp` 依赖）；`g++ 11` / `clang++ 14` 全严格告警（含 `-Wconversion -Wsign-conversion -Wdouble-promotion -Wundef`）清零；
  - **Rust / Python 包装层加固**：`rust.hpp` 零分配 `traj_at_time`、安全逐行路点与原地容量复用（`input_resize_intermediate_positions`/`input_set_intermediate_position`）、`Trajectory::at_time_into`、`WITH_CLOUD_CLIENT=OFF` 编译兼容及安全 `match`；`python.cpp` 补齐 `Result` 枚举/`Profile::t_sum`/移出 `filter_intermediate_positions`，并新增 `at_time(..., return_jerk=False)` 省去默认 jerk 堆分配；
  - 通过 `g++ 11` / `clang++ 14`、`TSan` 与 `-fsanitize=address,undefined,float-divide-by-zero -fno-sanitize-recover=all` 门禁验证。

## 构建与测试

### 工业级默认构建配置

库默认已切换为面向工业离线与嵌入式友好的保守配置：`PUBLIC cxx_std_17`、`BUILD_SHARED_LIBS=OFF`（静态库）、`BUILD_CLOUD_CLIENT=OFF`（零第三方网络依赖）、`POSITION_INDEPENDENT_CODE=ON`（兼容链接进下游 `.so`/Python 模块）。如需旧版默认动态库与云端路点能力，显式传入 `-DBUILD_SHARED_LIBS=ON -DBUILD_CLOUD_CLIENT=ON` 即可。

| CMake 选项 | 默认值 | 说明 |
| :--- | :---: | :--- |
| `BUILD_SHARED_LIBS` | `OFF` | 默认静态库（避免跨 `.so` PLT 开销并便于 LTO 内联） |
| `BUILD_CLOUD_CLIENT` | `OFF` | 默认关闭云端客户端与 `third_party` 公共头污染（开启需 C++ 异常支持） |
| `RUCKIG_ENABLE_TIMING` | `ON` | 设为 `OFF` 时跳过 `update()`/`advance()` 内两次 `steady_clock::now()` 并置 `calculation_duration = 0.0` |
| `RUCKIG_ENABLE_LTO` | `OFF` | 经 `CheckIPOSupported` 安全启用 IPO/LTO |
| `RUCKIG_ENABLE_FAST_MATH_ERRNO` | `OFF` | GCC/Clang 下启用 `-fno-math-errno` |
| `RUCKIG_ENABLE_NATIVE` | `OFF` | GCC/Clang 下启用 `-march=native` |

- `Cargo.toml` 默认不启用 `cloud` feature（可选 `--features cloud`），`rust_build.rs` 默认使用 C++17。
- `pyproject.toml` 默认显式传递 `BUILD_CLOUD_CLIENT=OFF` 与 `BUILD_SHARED_LIBS=OFF` 离线静态打包。

```bash
# 默认离线静态构建（C++17）
cmake -B build_static -DCMAKE_BUILD_TYPE=Release -DBUILD_BENCHMARK=ON
cmake --build build_static -j2
ctest --test-dir build_static --output-on-failure

# 工业高性能预设（LTO + -fno-math-errno + -march=native + 关闭计时）
cmake -B build_fast -DCMAKE_BUILD_TYPE=Release -DBUILD_BENCHMARK=ON \
  -DRUCKIG_ENABLE_LTO=ON -DRUCKIG_ENABLE_FAST_MATH_ERRNO=ON \
  -DRUCKIG_ENABLE_NATIVE=ON -DRUCKIG_ENABLE_TIMING=OFF
cmake --build build_fast -j2

# 传统动态库 + Cloud 客户端
cmake -B build_cloud -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=ON -DBUILD_CLOUD_CLIENT=ON
cmake --build build_cloud -j2
ctest --test-dir build_cloud --output-on-failure
```

严格 Sanitizer 验证示例：

```bash
g++ -O1 -g -std=c++17 -fsanitize=address,undefined,float-divide-by-zero -fno-sanitize-recover=all ...
```

## 多轴扩展性与实时性参考

以下对象体积（其中 `6/14/32 DoF` 为原地 Step 2 缓存实测值，其余为基线实测值）与栈峰值测于 `g++ 11 -O2 -fstack-usage`（`WITH_CLOUD_CLIENT=OFF`），单核延迟测于 Linux `taskset -c 0`（`Discrete + Time`，`DynamicDOFs` `p50 / p99`，对照 `8 kHz = 125 µs` 实时预算）：

| DOFs | `sizeof(Ruckig<N>)` | 栈上构造峰值 (`OFF`, 基线) | `Dyn p50 / p99` (`-mfma`, µs) | `Dyn p50 / p99` (`-mno-fma`, µs) |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 3,032 B | 4,224 B | 0.23 / 1.39 | 0.24 / 1.58 |
| 6 | 16,656 B | 20,752 B | 2.18 / 4.50 | 2.44 / 5.11 |
| 7 | 18,488 B | 24,048 B | 2.60 / 5.22 | 2.90 / 5.76 |
| 14 | 38,264 B | 47,216 B | 5.42 / 9.06 | 7.37 / 11.91 |
| 23 | 59,720 B | 76,944 B | 9.05 / 13.94 | 12.34 / 18.41 |
| 29 | 75,184 B | 96,800 B | 11.47 / 17.41 | 15.92 / 22.89 |
| 32 | 86,880 B | 106,720 B | 12.31 / 17.64 | 17.68 / 24.74 |
| 64 | 165,376 B | 212,512 B | — | — |

- 注：`DynamicDOFs(64)` 构造栈峰值仅 `2,192 B`；`0..64 DoF` 固定维与动态维热路径均严格 **0 堆分配**，`32 DoF` 在 `8 kHz (125 µs)` 预算下仍有 `~5×–7×` 裕度。
- `WITH_CLOUD_CLIENT=ON` 时 `Ruckig<N>` 体积均增加 `24 B`，`Output<64>` / `Trajectory<64>` 因 `profiles` 转堆分配分别降至 `2,672 B` / `584 B`。

### 工业级 A/B 实测性能对比（Zen 5 9950X，`taskset -c 0`，基线 `f85113a`）

> 客观物理边界说明：单核单次全新 3 阶求解中 `Step 1 + Step 2` 占 `90%–94.5%`，受硬件 `cbrt`/`acos` 下界制约（`14D` 理想 8 路吞吐下界 `970 ns`），不可能单核单次全新求解达成 `100x`；高倍数加速来自**脏轴增量复用、无重算 `advance()`、WCET 早退与多核批量并发**。

- **`calculate()` 工业性能预设（`LTO + -march=native + -fno-math-errno + TIMING=0`）vs 旧默认（`SHARED + CLOUD=ON`）**（3 轮交替 `p50_min`）：

  | 用例 | 旧默认 (`ns`) | 工业性能预设 (`ns`) | 加速比 | `FE_INVALID` |
  | :--- | ---: | ---: | ---: | ---: |
  | `Fix1` | 761 | **621** | **`1.23x`** | `0 → 0` |
  | `Fix6` | 5,290 | **4,619** | **`1.15x`** | `28 → 0` |
  | `Fix14` | 12,894 | **11,411** | **`1.13x`** | `39 → 0` |
  | `Dyn14` | 13,115 | **11,432** | **`1.15x`** | `39 → 0` |
  | `Dyn32` | 30,247 | **26,851** | **`1.13x`** | `56 → 0` |
  | `BT7` (`7 DoF`) | 9,218 | **8,195** | **`1.13x`** | `111 → 0` |
  | 天机 `marvin_hw`（21,377 帧 `avg_med`） | 21,138* | **19,583** | **`1.08x`**（`avg_min 1.11x`） | `1,426 → 0`（`max_dur_diff 1.01e-10 s`） |

  （*`marvin_hw` 基线列为同构 `STATIC + CLOUD=OFF`。）

- **无重算 `advance()`（`TIMING=0`）vs 基线 `update()`**（`diff = 0.0`）：

  | 维度 | 基线 `update()` (`ns`) | 新版 `advance()` (`ns`) | 加速比 |
  | :--- | ---: | ---: | ---: |
  | `Fix1` | 56.50 | **5.12** | **`11.04x`** |
  | `Fix6` | 87.79 | **15.93** | **`5.51x`** |
  | `Dyn14` | 227.28 | **35.37** | **`6.43x`** |
  | `Dyn32` | 452.54 | **75.65** | **`5.98x`** |

- **脏轴增量 `Step 1 + Step 2` 复用（工业性能预设，`diff = 0.0`，`avg_min`）**：

  | 维度 | `k=0`（无脏轴） | `k=1` 脏轴 | `k=2` 脏轴 | `k=7` 脏轴 |
  | :--- | ---: | ---: | ---: | ---: |
  | `14 DoF` | **`33.4x`** (`342 ns`) | **`7.2x`** (`1,624 ns`) | **`4.5x`** (`2,645 ns`) | **`1.81x`** (`6,881 ns`) |
  | `29 DoF` | **`25.6x`** (`904 ns`) | **`10.8x`** (`2,282 ns`) | **`7.3x`** (`3,461 ns`) | **`3.08x`** (`8,440 ns`) |
  | `32 DoF` | **`33.6x`** (`799 ns`) | **`11.5x`** (`2,357 ns`) | **`7.7x`** (`3,548 ns`) | **`3.31x`** (`8,643 ns`) |

- **WCET 炸弹早退（`real_repro07_all_dofs`, `ret=-101`）**：`6D: 56.72 → 7.79 µs (7.28x)`、`14D: 132.23 → 7.84 µs (16.9x)`、`32D: 305.51 → 7.82 µs (39.1x)`。

## 实测验证效果

### A. 多轴（1–64 DoF）与全频段（10 Hz–10 kHz）泛化实测

以下图表与明细表均由本仓库 C++ 库实测日志与导出程序直接生成（单核 `taskset -c 0`，零编造数据）：

#### 1. `1–32 DoF` 单核实时延迟扩展、19 档控制频率精度与 `10 kHz` 长程零漂移

![多轴扩展性延迟、19 档控制频率精度与 10 kHz 长程零漂移](doc/multi_dof_scaling_and_rates.png)

#### 2. 多轴代表性全四阶（位置 / 速度 / 加速度 / Jerk）闭环规划曲线

![6 轴在线重规划、8 轴跨 5 数量级异构同步与 29 轴人形含刹车同步的位置、速度、加速度与加加速度曲线](doc/multi_dof_trajectories_demo.png)

上图为 `4 × 3` 全四阶实测规划曲线（自上而下依次为 **Position / Velocity / Acceleration / Jerk**，第 4 行以阶跃呈现真实加加速度控制量与 `±j_max` 硬限幅）：

- **6 DoF 工业臂（`1 kHz`）**：`t = 0.28 s` 在线切换目标无顿挫重规划（`p/v/a` 全程 `C²` 连续），`1,575` 拍同步到达（`1.575 s`），`sync_err = 2.22e-16 s`，`max_p_err = 4.44e-16`，`max_v_err = 3.20e-16`，`max_a_err = 0`，全轨迹 `max |v/v_max| = |a/a_max| = |j/j_max| = 1.0`。
- **8 DoF 异构轴（`500 Hz`）**：6 旋转关节（`rad`）+ 地轨（`0 → 4500 mm`）+ 高精度夹爪（`0 → 0.06 m`）跨 5 个数量级，`2.950 s` 严格同拍到达，`sync_err = 4.44e-16 s`，最大相对位置误差 `2.96e-16`，全轨迹 `max |v/v_max| = |a/a_max| = |j/j_max| = 1.0`。
- **29 DoF 人形全身（`1 kHz`, `DynamicDOFs`）**：腿 12 + 腰 3 + 双臂 14 轴分组异速，4 关节注入 `±1.35× v_max`（其中 2 关节叠加 `±1.30× a_max`）冲击扰动，触发 `BrakeProfile` 将位置过冲（`[-0.57, +2.70]`）、速度与加速度平滑拉回 `[-1, 1]` 硬限幅带（刹车后 `max |v/v_max| = 0.9991`、`max |a/a_max| = 1.0`，全程含刹车段 `max |j/j_max| = 1.0`），`1.252 s` 全 29 轴同拍归零（`sync_err = 2.22e-16 s`）。

#### 3. 全谱系多形态机器人实测明细表（`-O3 -mfma`）

| 轴数与典型形态 | 测试频率 | 规模（拍数 / 求解次数） | 最大同步误差 (`s`) | 限幅 / 连续性 / 报错违例 |
| :--- | :--- | ---: | ---: | ---: |
| `1 DoF` 高速直线模组 | `4 / 8 kHz` | `120,000` / `38` | `0`（单轴） | `0` |
| `2 DoF` 云台视觉追踪 | `60 / 120 Hz` | `5,400` / `5,400` | `6.0e-17` | `0` |
| `3 DoF` Delta 分拣臂 | `1 / 2 kHz` | `30,000` / `224` | `8.0e-17` | `0` |
| `4 DoF` SCARA 码垛 | `500 / 1000 Hz` | `22,500` / `76` | `3.0e-16` | `0` |
| `6 DoF` 工业臂（重规划 + 跟踪） | `125 / 250 / 500 / 1000 Hz` | `30,000` / `893` | `2.0e-16` | `0` |
| `7 DoF` 协作臂（`10–50 Hz` VLA → `1 kHz`） | `1 kHz`（异步） | `80,000` / `2,003` | `2.0e-16` | `0` |
| `8 DoF` 异构（旋转 + 地轨 + 夹爪） | `500 Hz`（示图） | `1,475` / `1` | `4.4e-16` | `0` |
| `12 DoF` 四足 / 双臂基础 | `250 / 500 / 1000 Hz` | `17,500` / `300` | `2.0e-16` | `0` |
| `14 DoF` 天机双臂（4 份真实 IK CSV） | `100 / 200 / 500 / 1000 Hz` | `1,122,298` / `1,096,925` | `7.0e-16` | `0` |
| `16 DoF` 移动双臂（`Pos + Vel` 混编） | `500 Hz` | `10,000` / `100` | `1.0e-16` | `0` |
| `23 DoF` 人形全身（`RL 50 Hz` + 刹车） | `500 / 1000 Hz` | `15,000` / `1,020` | `4.0e-16` | `0` |
| `29 DoF` 人形全身（`RL 50 Hz` + 刹车） | `500 / 1000 Hz` | `15,000` / `1,020` | `4.0e-16` | `0` |
| `32 DoF` 双臂 + 灵巧手（混合全同步/接口） | `500 Hz` | `5,000` / `102` | `1.0e-14` | `0` |
| `64 DoF` 高维对抗阻塞交叠 + 跨 10 量纲 | 连续 / 离散 Fuzz | 对抗 `400` + 混编 `1,500` 例 | 全部达标 | `0` |

（注：`8 DoF` 亦于单核基准测得 `DynamicDOFs p50/p99 = 2.94 / 5.61 µs`；`64 DoF` 数据来自 4 工具链对抗 Fuzz，与 `1–32 DoF` 独立编译均零报错。）

### B. 天机 Marvin M6 双臂 14 轴真实 IK 数据实测

以下图表均由本仓库 C++ 库 (`libruckig.so`) 在 4 份天机 Marvin M6 双臂 14 轴真实 IK 数据（200 Hz / 106.89 s / 21,378 帧）上直接实测导出：

#### 1. 裸 IK 剧烈跳变平滑效果（`dls_raw` 最剧烈窗口：`J5_R`，单拍 `Δq = 2.953 rad`）

![天机 14 轴真实数据平滑效果](doc/tianji_14dof_smoothing.png)

#### 2. 双臂 14 轴多轴时间同步与全长峰值加加速度抑制

![14 轴多轴时间同步与峰值加加速度对比](doc/tianji_14dof_sync_and_limits.png)

#### 3. 200 Hz 在线实时耗时与同步精度（4 × 21,377 = 85,508 次 `update()`）

![14 轴在线实时性能与同步误差统计](doc/tianji_14dof_latency_and_sync_err.png)

## 实测验证指标

- **单元测试**：`test-target 1000000`（全量 7 套串行构建全部 **GREEN**、`0` 源码告警）
  - CMake 默认（`STATIC + CLOUD=OFF + C++17`）、`g++ -std=c++17 -O3 -mfma`、`-mno-fma`、`clang++ 14 -O3`、工业性能预设（`LTO + -fno-math-errno + -march=native + TIMING=0`）、`ASan+UBSan+float-divide-by-zero`（`C++20 -O2 -mfma`）：**`27/27` 用例、`5,522,472 / 5,522,472` 断言全通过**（`0` Sanitizer 错）；
  - CMake 传统（`SHARED + CLOUD=ON`）：**`27/27` 用例、`5,522,471 / 5,522,471` 断言全通过**（少 1 条系已知 `#if !defined WITH_CLOUD_CLIENT`）；
  - **专项门禁**：严格告警（`g++`/`clang++` 含 `-Wconversion -Wsign-conversion -Wdouble-promotion -Wundef`）`0` 告警；`-fno-exceptions -fno-rtti` 实跑 `<6>`/`<0>` 通过；`10/10` 热路径（含 `advance()`、裸指针 `at_time()`、原地 Step 2 复用、`rust::traj_at_time`）全局 `operator new == 0`；`120k` 随机 `feenableexcept(FE_INVALID)` 陷阱 `0` 触发 / `0` `SIGFPE`；
  - 定点回归实测：`10 kHz / 1000 s`（1,000 万拍）`Discrete` `delta_ticks=0, out.time-dur=0`；`4 kHz/100 s`、`8 kHz/100 s`、`300 Hz/500 s` `Cont/Disc` `6/6 diff_tick=0`；外部 `output.time = NaN/±Inf` `3/3` 返回 `-100` 零传播。
- **泛化多形态与多频实测**（全谱系多形态与多频率实测）：
  - `1–32 DoF` 47 组多机器人形态（滑台/云台/Delta/SCARA/工业臂/协作臂 VLA/四足/天机 14 轴 `100/200/500/1000 Hz` 4 CSV 多频重采样/移动双臂/23 & 29 DoF 人形/32 DoF 灵巧手）：单编译器 `1,472,698` 拍、超 `110 万` 次求解，`real_bad=0`、`limC/limPB=0`、`endV 违例=0`（实际终点速度误差 `<= 7e-11`）；
  - `19` 档频率矩阵（`10 Hz–8 kHz`）+ 时钟抖动/动态升降频 + 高频长程 `Discrete` 400 万拍累加：单编译器 `62,738` 拍 `real_bad=0`，`Discrete` 4M 拍 `tick_diff=0`、`drift_p<=2.44e-15`；
  - 异构 8 线程并发（`1@8kHz`, `6@1kHz`, `14@200Hz`, `29@1kHz`, `32@200Hz`, `Dyn(32)@30Hz`, `Dyn(14)@8kHz`, `Dyn(0)@1kHz`）：`TSan` 与 `ASan+UBSan+float-divide-by-zero` 全 `0` 错误。

## 部署注意事项

1. **上游输入钳位**：若上游 QP/MPC 求解器存在 `1e-14` 量级的浮点残差，送入 Ruckig 前需先对 `target_velocity` / `target_acceleration` 做严格限值包络钳位，否则零容差校验会返回 `-100 (ErrorInvalidInput)`。
2. **位置软限位与耦合约束**：本库不直接内置关节位置上下限或手腕差速耦合约束，真机链路应配合上游安全滤波器或外层保护使用。
3. **嵌入式栈空间红线**（计入约 `9 KiB` 最深求解调用链）：
   - `32 KiB` 实时线程栈：仅限 `N <= 8`（`N >= 12` 必须使用堆/静态预分配或 `DynamicDOFs`）；
   - `64 KiB` 实时线程栈（如部分 QNX/嵌入式配置）：`N = 14` 已逼近上限（`~56 KiB`），`N >= 16` 必须改为堆/静态预分配或 `DynamicDOFs`；
   - `128 KiB` 实时线程栈：`N >= 32`（`~116 KiB`）及 `N = 64`（`~221 KiB`）必须改为堆/静态预分配或 `DynamicDOFs`。
4. **周期切换与 `Continuous` / `Discrete` 契约**：
   - `Discrete` 模式下运行时修改 `otg.delta_time` **不会**自动重算，切频后须显式调用 `otg.reset()` 以按新周期重离散化；逐拍变步长/时钟抖动闭环请使用 `Continuous`；
   - `Continuous` 按既有契约不设提前 `finished_tol`，不可提前于 `duration` 结束；`Discrete` 与 `Continuous` 恒频模式均内置定步长计数消除长程累加漂移（`10 kHz / 1000 s` 实测零误差）；
   - `Trajectory::at_times` 现已统一使用 `std::vector` 参数签名（不再随 `WITH_CLOUD_CLIENT` 切换）。
5. **硬实时控制环建议**：
   - 库默认已使用 `BUILD_CLOUD_CLIENT=OFF` 与 `BUILD_SHARED_LIBS=OFF` 静态离线构建；硬实时控制环建议使用默认无异常 `Ruckig<...>`（`throw_error = false`）C++ 核心接口（可按需启用 `-fno-exceptions -fno-rtti`、`-DRUCKIG_ENABLE_TIMING=OFF` 与显式零比对 `advance()`；热路径严格零堆分配、无锁无全局可变状态，普通无重算 `update()` 单拍 `< 0.5 µs`、`advance()` 低至 `5–76 ns`）；硬实时内环勿直接经由 Python/Rust FFI 封装层调用；
   - `<= 1 kHz (1000 µs)` 下全自由度均具充分裕度；`4–8 kHz (250–125 µs)` 硬实时部署建议配合 CPU 核隔离与 `SCHED_FIFO`，并对上游输入做好物理量纲与限幅钳位（`t_min > 7.6e3` 极端非对称输入已由早退机制拦截在 `~10 µs` 级，但仍应避免病态参数引发其它冷路径全量回退）。

## 许可证

本项目基于 MIT 许可证开源，并在其基础上完成工业级多轴时间同步加固与缺陷修复。完整版权声明与许可条款请见 [LICENSE](LICENSE)。
