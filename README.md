# Origami Robot INS v2

四 IMU 折纸机器人的**多 IMU 公共惯性导航、共享支点与固定距离约束、闭环机构运动学形态重建**。

当前主线为 `v2`。六 IMU v1 代码保留在 `main`。本分支移除旧六 IMU 入口、ROS 2 包装、嵌入式实验及历史测试程序，保留四 IMU 仍依赖的公共惯导和 SO(3) 数学模块。

## 当前方法

1. 四颗 IMU 分别固定在四块橙/蓝板片的面积中心和厚度中面，安装外参不随运动变化。
2. 使用原始时间戳和静止初始化，四路世界系加速度等权积分公共位置、速度，陀螺传播各 IMU 姿态。
3. 共享支点与固定距离约束只修正相对位置、速度，保持公共状态不变，不修正姿态和零偏。
4. 独立闭环机构优化从估计位姿恢复八板、关节角和 P1。固定公共质心，使用 SO(3) 姿态残差和时间先验，不向公共惯导反馈。

原始 XML、数据和外参不改动。后端切边与前端 weld 的模型失配以软连接残差报告，不通过裁剪角度隐藏。正常估计不读取记录真实位姿，记录对照只用于离线评价。

## Windows / MATLAB

基础 MATLAB 即可使用，不要求 ROS 2、CMake 或 Optimization Toolbox。在项目根目录运行：

```matlab
addpath('matlab');
animate_robot;                         % 默认约束后完整形态
animate_shape_fix('Speed',3);           % 三组对照回放
run_kinematic_shape;                   % 重新求解，不修改公共导航
animate_shape_fix('Time',36.9,'View','xz','MaxFrames',1);
animate_shape_fix('Time',66.123,'View','xy','MaxFrames',1);
animate_robot('recorded');             % 记录位姿对照
```

默认以 P1 为原点、世界方向坐标轴、单位 mm，固定等比例。`Frame='world'` 显示世界位置，`Frame='rear'` 为额外的后板方向参考视图。导出状态为 10 Hz，加速回放不代表在线优化频率。

`results/` 不上传 Git。已有工作区保留当前运行必需缓存，新克隆需要本地记录并先生成导航输出。内部 CSV 模式字段保留兼容名称，不代表额外方案。

## 生成导航输出

原始记录放在 `data/v2/imu_datav2.csv` 和 `data/v2/node_positions.csv`，不上传 CSV/NPZ。见 [数据说明](data/v2/README.md)。

可选 C++ 导航需要 C++17、Eigen3、nlohmann_json。Python 导出需要 NumPy 和 SciPy。从项目根目录执行：

```bash
python -m pip install -r requirements.txt
python -m single_cell.geometry robot/v2/single_cell_crawler.xml config/single_cell_geometry.json
cmake -S . -B build/v2 -DCMAKE_BUILD_TYPE=Release
cmake --build build/v2 --config Release
build/v2/single_cell_navigation results/single_cell_research_baseline
python -m single_cell.research_baseline --reuse
```

Windows 多配置生成器的可执行文件通常在 `build/v2/Release/`，按实际路径运行。之后在 MATLAB 执行 `run_kinematic_shape`。离线导出器可读记录用于评价列，但这些值不进入导航或形态求解。

## 目录

| 路径 | 用途 |
|---|---|
| config/single_cell*.json | 四 IMU 配置、几何、安装外参 |
| robot/v2/ | 原始模型与安装示意图 |
| src/、include/ | 四节点联合滤波和公共惯导数学 |
| single_cell/ | 当前导航入口、数据读取、几何提取与导出 |
| matlab/ | 形态优化、回放、公共导航重积分 |
| oral/v2_20261202/ | 仅本地：最终 PPT、中文演讲稿，视频已内嵌，不上传 |
| results/ | 当前运行缓存，Git 忽略 |
| docs/problems/ | 本地问题分析与改进方向，Git 忽略 |

已在本机 MATLAB 全程验证导航重积分、1370 帧重建和回放。内部形态改善不能替代世界定位精度，也不宣称完整统计一致性或 MCU 实时性能。C++ 瘦身保留原传播、相对更新和初始化数值表达式；本机缺少 C++ 编译器，瘦身入口未在此环境重新编译。
