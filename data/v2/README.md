# 四 IMU 本地数据

本目录保留原始 `imu_datav2.csv` 和 `node_positions.csv`，CSV/NPZ 不上传 Git，也不覆盖或改写。

时间单位 s，位置 m，角速度 rad/s，比力 m/s²。四元数 wxyz，世界 +Z 向上，重力补偿为 R_WI*f_I+[0,0,-9.81]。四颗 IMU 均位于对应板片面积中心与厚度中面。

正常导航只读取时间、角速度、比力。记录姿态、世界位置和节点仅供离线核验。`instrumentation.py` 保留采集字段定义，模型为 `robot/v2/single_cell_crawler.xml`。
