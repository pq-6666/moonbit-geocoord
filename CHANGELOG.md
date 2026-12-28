# 更新日志

## 2026-12-28

- 新增工程平面坐标作业层：带号坐标加剥（`with_zone_prefix` / `strip_zone_prefix`）、高斯换带（`gauss_rezone`）、子午线收敛角（`meridian_convergence`）、投影长度变形与含高程归化的综合长度变形（`scale_factor` / `combined_scale_factor`）。
- 测试由 14 个增至 17 个，全部通过；示例程序增加带号坐标、换带、收敛角与长度变形演示。
- 项目申报书按初审意见修订：重新定位为国内工程平面坐标作业层，附同一坐标对照案例。

## 2026-12-26

- 首个版本：WGS84 / GCJ-02 / BD-09 互转、CGCS2000 高斯-克吕格投影正反算、Haversine 与 Vincenty 大地线距离。
- 14 个测试全部通过，含天安门已知坐标参考值、五城市高斯往返与 Vincenty 论文经典算例。
