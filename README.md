# moonbit-geocoord

大地测量坐标转换库（MoonBit 实现）：WGS84 / GCJ-02 / BD-09 互转、高斯-克吕格投影正反算（3 度带 / 6 度带）、大地线距离（Haversine / Vincenty）。

国内做 GIS、测绘、地质数据处理时，坐标系对不齐是最常见的坑：GPS 采集的是 WGS84，高德/腾讯地图是 GCJ-02，百度地图是 BD-09，工程图纸和国土数据又常用 CGCS2000 高斯平面坐标。这个库把这四套坐标之间的转换收进一个零依赖的 MoonBit 包，每条公式都有参考值测试守着。

## 功能

| 模块 | 能力 |
|---|---|
| `src/coord` | WGS84 ↔ GCJ-02 ↔ BD-09 互转；GCJ-02 逆变换迭代求解（精度约 1e-9 度）；境外坐标不偏移 |
| `src/projection` | 高斯-克吕格正反算（CGCS2000 椭球）；3 度带 / 6 度带带号与中央子午线计算；带内毫米级精度 |
| `src/distance` | Haversine 球面距离、Vincenty 椭球大地线距离（WGS84）、初始方位角 |

算法来源均在源码注释中注明：GCJ-02 采用公开近似偏移算法（Krasovsky 1940 椭球参数），高斯投影为《大地测量学》标准级数展开，Vincenty 为 1975 年论文反解公式。

> 注意：GCJ-02 / BD-09 是近似偏移，适用于地图展示与数据对齐，不能替代测绘级坐标转换成果。

## 安装

需要 [MoonBit 工具链](https://www.moonbitlang.com/download/)。克隆仓库后在项目根目录即可构建与测试：

```bash
git clone https://github.com/pq-6666/moonbit-geocoord
cd moonbit-geocoord
moon test
moon run cmd/main
```

作为依赖引入其他 MoonBit 项目时，在 `moon.mod` 中声明后按包路径导入 `pq-6666/moonbit-geocoord/src/coord` 等子包。

## 使用示例

```moonbit
fn main {
  // 宜昌（WGS84）
  let wgs : @coord.LngLat = { lng: 111.2865, lat: 30.6919 }
  let gcj = @coord.wgs84_to_gcj02(wgs) // 高德坐标
  let bd = @coord.wgs84_to_bd09(wgs) // 百度坐标
  println("GCJ-02: \{gcj.lng}, \{gcj.lat}")
  println("BD-09: \{bd.lng}, \{bd.lat}")

  // 高斯投影（3 度带，CGCS2000）
  let zone = @projection.zone3(wgs.lng) // 37
  let cm = @projection.central_meridian3(zone) // 111
  let xy = @projection.gauss_forward(wgs.lng, wgs.lat, cm)
  println("x=\{xy.x} m, y=\{xy.y} m")
  let (lng2, lat2) = @projection.gauss_inverse(xy, cm)

  // 大地线距离：宜昌 -> 武汉
  let d = @distance.vincenty_m(wgs.lng, wgs.lat, 114.3055, 30.5928)
  println("\{d / 1000.0} km") // 约 289.6 km
}
```

完整可运行示例见 `cmd/main/main.mbt`，`moon run cmd/main` 输出：

```
宜昌 WGS84: 111.2865, 30.6919
宜昌 GCJ-02（高德）: 111.29215956362572, 30.689461022340936
宜昌 BD-09（百度）: 111.29872470906832, 30.69514957246535
3 度带带号: 37，中央子午线: 111
高斯平面坐标（CGCS2000）: x=3396851.2855755715 m, y=527449.6023234702 m
反算回经纬度: 111.2865, 30.691900000000054
宜昌到武汉大地线距离: 289.5975382625338 km
```

## 测试

```bash
moon test
```

14 个测试全部通过，覆盖：

- 天安门 WGS84 → GCJ-02 / BD-09 已知参考值（容差 1e-9 度）
- GCJ-02、BD-09 往返一致性，境外坐标不偏移
- 高斯正算参考值（容差 1 mm）、五城市正反算往返（容差 1e-8 度）、分带计算
- Vincenty 1975 论文经典算例（Flinders Peak → Buninyong，54972.271 m）
- Haversine 参考值、方位角正北/正东校验

## 许可证

MIT，见 [LICENSE](LICENSE)。

## 说明

本项目为 MoonBit 线上开源黑客松参赛作品，开发过程中使用 AI 辅助编写与测试，算法选型、参考值校验与验收演示由作者负责。作者背景为地质工程，坐标转换是日常数据处理中的真实需求。
