# 四 IMU 闭环机构形态重建

入口为基础 MATLAB 的 `run_kinematic_shape`、`animate_shape_fix` 和 `animate_robot`，使用方式见根目录 README。正常求解只读取估计 IMU 状态、原模型与安装外参，不读取记录真值，不反馈公共导航。

变量为根旋转、七个物理铰链和腰部转动坐标。公共质心平移消元固定。两个 XML 腰部连接点保留一个转动自由度，后端下侧铰链和前端 weld 作为显式软切边。所有原始连接的失配和角度超限均报告，不通过修改原 XML 或裁剪角度伪造闭合。

残差分别按 m、rad 与连续性尺度加权，使用基础 MATLAB 阻尼 Gauss-Newton/LM，中央数值雅可比。固定权重几何最小二乘不宣称统计最优，数值收敛不等于完整物理模型通过。

默认回放采用 P1 原点、世界方向坐标轴、mm 和固定比例。记录位姿对照明确用于诊断，不能解释为生产估计。形态输出保存在本地忽略的 results/single_cell_shape_fix，基线输出在 results/single_cell_research_baseline。清理后仅保留运行缓存，不保留历史实验报告与临时测试。
