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
  - 修复 `src/wrapper/rust.hpp` & `rust.rs` 安全逐行路点接口（根治锯齿行越界读与 256 路点静默截断）、`WITH_CLOUD_CLIENT=OFF` 编译兼容、`ControlInterface`/`Synchronization` 安全 `match` 及 `copy_cxx_vec` 容量复用；
  - 补齐 `src/wrapper/python.cpp` 的 `Result` 枚举（`ErrorTrajectoryDuration`、`ErrorZeroLimits`）、`Profile::t_sum` 并将 `filter_intermediate_positions` 移出 `WITH_CLOUD_CLIENT` 条件编译；
  - 通过 `g++ 11` / `clang++ 14`、`TSan` 与 `-fsanitize=address,undefined,float-divide-by-zero -fno-sanitize-recover=all` 门禁验证。

## 构建与测试

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_BENCHMARK=ON
cmake --build build -j
ctest --test-dir build --output-on-failure
```

关闭 Cloud 客户端（纯离线零第三方网络依赖）：

```bash
cmake -B build_offline -DCMAKE_BUILD_TYPE=Release -DBUILD_CLOUD_CLIENT=OFF
cmake --build build_offline -j
ctest --test-dir build_offline --output-on-failure
```

严格 Sanitizer 验证示例：

```bash
g++ -O1 -g -std=c++17 -fsanitize=address,undefined,float-divide-by-zero -fno-sanitize-recover=all ...
```

## 多轴扩展性与实时性参考

以下对象体积与栈峰值测于 `g++ 11 -O2 -fstack-usage`（`WITH_CLOUD_CLIENT=OFF`），单核延迟测于 Linux `taskset -c 0`（`Discrete + Time`，`DynamicDOFs` `p50 / p99`，对照 `8 kHz = 125 µs` 实时预算）：

| DOFs | `sizeof(Ruckig<N>)` | 栈上构造峰值 (`OFF`, 基线) | `Dyn p50 / p99` (`-mfma`, µs) | `Dyn p50 / p99` (`-mno-fma`, µs) |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 3,032 B | 4,224 B | 0.23 / 1.39 | 0.24 / 1.58 |
| 6 | 15,912 B | 20,752 B | 2.18 / 4.50 | 2.44 / 5.11 |
| 7 | 18,488 B | 24,048 B | 2.60 / 5.22 | 2.90 / 5.76 |
| 14 | 36,528 B | 47,216 B | 5.42 / 9.06 | 7.37 / 11.91 |
| 23 | 59,720 B | 76,944 B | 9.05 / 13.94 | 12.34 / 18.41 |
| 29 | 75,184 B | 96,800 B | 11.47 / 17.41 | 15.92 / 22.89 |
| 32 | 82,912 B | 106,720 B | 12.31 / 17.64 | 17.68 / 24.74 |
| 64 | 165,376 B | 212,512 B | — | — |

- 注：`DynamicDOFs(64)` 构造栈峰值仅 `2,192 B`（构造期恒为 `44` 次堆分配，约 `3,840 B × N + 32 B`）；`0..64 DoF` 固定维与动态维热路径均严格 **0 堆分配**，`32 DoF` 在 `8 kHz (125 µs)` 预算下仍有 `~5×–7×` 裕度。
- `WITH_CLOUD_CLIENT=ON` 时 `Ruckig<N>` 体积均增加 `24 B`，`Output<64>` / `Trajectory<64>` 因 `profiles` 转堆分配分别降至 `2,672 B` / `584 B`。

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

（注：`8 DoF` 亦于 `gen3` 单核基准测得 `DynamicDOFs p50/p99 = 2.94 / 5.61 µs`；`64 DoF` 数据来自 4 工具链对抗 Fuzz，与 `1–32 DoF` 独立编译均零报错。）

### B. 天机 Marvin M6 双臂 14 轴真实 IK 数据实测

以下图表均由本仓库 C++ 库 (`libruckig.so`) 在 4 份天机 Marvin M6 双臂 14 轴真实 IK 数据（200 Hz / 106.89 s / 21,378 帧）上直接实测导出：

#### 1. 裸 IK 剧烈跳变平滑效果（`dls_raw` 最剧烈窗口：`J5_R`，单拍 `Δq = 2.953 rad`）

![天机 14 轴真实数据平滑效果](doc/tianji_14dof_smoothing.png)

#### 2. 双臂 14 轴多轴时间同步与全长峰值加加速度抑制

![14 轴多轴时间同步与峰值加加速度对比](doc/tianji_14dof_sync_and_limits.png)

#### 3. 200 Hz 在线实时耗时与同步精度（4 × 21,377 = 85,508 次 `update()`）

![14 轴在线实时性能与同步误差统计](doc/tianji_14dof_latency_and_sync_err.png)

## 实测验证指标

- **单元测试**：`test-target 1000000`（含 100 万级随机轨迹及全部回归套件，含 `generalization-dofs-and-rates` 新增 `10,268` 断言、耗时 `< 0.01 s`）
  - `WITH_CLOUD_CLIENT=ON` Release（`g++ 11 -O3 -mfma`）：**`26/26` 用例、`5,512,361/5,512,361` 断言全通过**（`3.48 s`，`0 warning`）
  - `WITH_CLOUD_CLIENT=OFF`（`g++ 11 -O3 -mfma` / `-mno-fma`、`clang++ 14 -O3`）：**`26/26` 用例、`5,512,362/5,512,362` 断言全通过**（`g++ -O3 -mfma` `3.41 s` / `-mno-fma` `3.72 s` / `clang++` `5.75 s`，`0 warning`）
  - `WITH_CLOUD_CLIENT=ON` + `ASan+UBSan+float-divide-by-zero`（`g++ 11 -O2 -mfma -fno-sanitize-recover=all`）：**`26/26` 用例、`5,512,361/5,512,361` 断言全通过**（`10.47 s`，`0 warning`）
  - 定点回归实测：`10 kHz / 1000 s`（1,000 万拍）`Discrete` `delta_ticks=0, out.time-dur=0`；`4 kHz/100 s`、`8 kHz/100 s`、`300 Hz/500 s` `Cont/Disc` `6/6 diff_tick=0`；外部 `output.time = NaN/±Inf` `3/3` 返回 `-100` 零传播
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
   - `Trajectory::at_times` 参数容器类型随 `WITH_CLOUD_CLIENT` 切换（`OFF` 为 `std::array<T, 1>`，`ON` 为 `std::vector<T>`）。
5. **硬实时控制环建议**：
   - 硬实时控制环建议使用 `-DBUILD_CLOUD_CLIENT=OFF` 与默认无异常 `Ruckig<...>`（`throw_error = false`）C++ 核心接口（热路径严格零堆分配、无锁无全局可变状态，普通无重算 `update()` 单拍 `< 0.5 µs`）；硬实时内环勿直接经由 Python/Rust FFI 封装层调用；
   - `<= 1 kHz (1000 µs)` 下全自由度均具充分裕度；`4–8 kHz (250–125 µs)` 硬实时部署建议配合 CPU 核隔离与 `SCHED_FIFO`，并对上游输入做好物理量纲与限幅钳位，避免极端病态非对称参数触发冷路径全量回退（最坏可达 `~500 µs` 量级）。

## 许可证

本项目基于 MIT 许可证开源，并在其基础上完成工业级多轴时间同步加固与缺陷修复。完整版权声明与许可条款请见 [LICENSE](LICENSE)。
