# ruckig-industrial

面向工业机械臂（1–14 DoF）的实时加加速度受限（Jerk-limited）多轴时间同步轨迹规划库，基于 C++17/C++20 实现，热路径零堆分配。

仓库地址：`https://github.com/zhoujie19961123/ruckig-industrial`

## 核心特性

- **多轴严格时间同步**：支持 `Time`、`Phase`、`TimeIfNecessary`、`None` 多种同步策略与 `Continuous` / `Discrete` 时长离散化。
- **实时与安全设计**：求解与采样热路径零动态内存分配；事务暂存（`work_profiles` / `commit_trajectory` 与 Cloud `staged_traj`），计算失败时绝不污染已生效轨迹或重置 `output.time`。
- **多自由度与容器兼容**：支持固定维 `Ruckig<DOFs>` 与动态维 `Ruckig<DynamicDOFs>`；通过纯 C++17 SFINAE 兼容无 `.size()` 的自定义固定向量类型及 `Eigen` 向量。
- **工业级数值鲁棒性**：
  - 按自由度自动进行 2 的幂次空间/时间 `(S, tau)` 归一化与特征时间尺度预缩放，覆盖微米/千米极端量纲、大偏置坐标（`p0 = 1e6+`）及静止饱和轴亚 epsilon 残余速度/加速度噪声；
  - 对 `VelocityThirdOrderStep2` / `PositionSecondOrderStep2` 的大时长 `tf` 分支实施分子有理化，消除灾难性相消；
  - 修复 `solve_quart_monic` / `solve_cubic` 尺度无关容差与 `PositionThirdOrderStep1` 反对称近重根漏解；
  - 统一 `Block::deduplicate_even_profiles` 零分配去重，覆盖 `count = 3/4/5/6/7/8` 接缝重复、双接触缝隙与奇校验失败关闭，修复 `Block::get_profile` 排序；
  - 修复 `Phase` 同步非均匀限值共线有效限值收紧时的初段速度包络复检与零控制段提取，确保无超速且保持轴排列不变性；
  - 全面消除 `profile.hpp` 在限值 `>= 16384` 时的 IEEE-754 精度吞没问题、非对称零限值上下界倒置及 3 阶零速度限值有限上界阻塞；
  - 修复 `Trajectory::state_to_integrate_from` 长期保持阶段（`af == 0`）的残余加速度二次漂移，以及 `Profile::get_first_state_at_position` 无量纲分段单调求根与 `check_position_extremum` Citardauq 稳定公式；
  - 通过 `-fsanitize=address,undefined,float-divide-by-zero -fno-sanitize-recover=all` 门禁检查，清理 Step 1/Step 2 除零与次正规下溢风险。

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

## 实测验证效果

以下图表均由本仓库 C++ 库 (`libruckig.so`) 在 4 份天机 Marvin M6 双臂 14 轴真实 IK 数据（200 Hz / 106.89 s / 21,378 帧）上直接实测导出：

### 1. 裸 IK 剧烈跳变平滑效果（`dls_raw` 最剧烈窗口：`J5_R`，单拍 `Δq = 2.953 rad`）

![天机 14 轴真实数据平滑效果](doc/tianji_14dof_smoothing.png)

### 2. 双臂 14 轴多轴时间同步与全长峰值加加速度抑制

![14 轴多轴时间同步与峰值加加速度对比](doc/tianji_14dof_sync_and_limits.png)

### 3. 200 Hz 在线实时耗时与同步精度（4 × 21,377 = 85,508 次 `update()`）

![14 轴在线实时性能与同步误差统计](doc/tianji_14dof_latency_and_sync_err.png)

## 实测验证指标

- **单元测试**：`test-target`（含 262,144 条随机轨迹及全部 P0/P1/P2 回归套件）
  - Release / `WITH_CLOUD_CLIENT=ON` & `OFF`：`22/22` 用例全通过（`ctest` ~`0.93s`）
  - GCC 11.4 `ASan + UBSan + float-divide-by-zero (-fno-sanitize-recover=all)`：`22/22` 用例、`1,443,790/1,443,790` 断言通过
  - Clang 14 `-O2 -Wall -Wextra -Wpedantic -Werror`：`22/22` 用例、`1,443,791/1,443,791` 断言通过
- **真实机械臂 14 轴数据验证**（4 份双臂 200 Hz / 21,378 帧 CSV，54 种模式 × 21,377 帧 = **1,154,358 次 14 轴求解**）：
  - `-110` / `-111` / `-104` 求解报错：**0**
  - 3 份平滑控制数据最大 14 轴同步偏差：`<= 1.96e-15 s`（全模式含极端未平滑输入 `<= 3.64e-12 s`）
  - 限幅越界、`C²` 连续性断层、积分误差、`NaN`、热路径堆分配：**全部 0**
  - 200 Hz 14 轴稳态平均延迟：`13 ~ 23 µs`

## 部署注意事项

1. **上游输入钳位**：若上游 QP/MPC 求解器存在 `1e-14` 量级的浮点残差，送入 Ruckig 前需先对 `target_velocity` / `target_acceleration` 做严格限值包络钳位，否则零容差校验会返回 `-100 (ErrorInvalidInput)`。
2. **位置软限位与耦合约束**：本库不直接内置关节位置上下限或手腕差速耦合约束，真机链路应配合上游安全滤波器或外层保护使用。
3. **嵌入式栈空间**：由于事务暂存 `work_profiles`，`Ruckig<14>` 对象体积约为 `36.5 KB`；栈空间小于 `64 KB` 的实时线程建议静态分配或在初始化阶段堆分配。

## 许可证

本项目基于 MIT 许可证开源，并在其基础上完成工业级多轴时间同步加固与缺陷修复。完整版权声明与许可条款请见 [LICENSE](LICENSE)。
