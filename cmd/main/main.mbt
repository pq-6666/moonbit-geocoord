///|
/// moonbit-geocoord 使用示例：以宜昌三峡大学附近坐标演示
/// 三套坐标互转、高斯投影与大地线距离。
/// 运行：moon run cmd/main
fn main {
  let wgs : @coord.LngLat = { lng: 111.2865, lat: 30.6919, } // 宜昌（WGS84）
  let gcj = @coord.wgs84_to_gcj02(wgs)
  let bd = @coord.wgs84_to_bd09(wgs)
  println("宜昌 WGS84: \{wgs.lng}, \{wgs.lat}")
  println("宜昌 GCJ-02（高德）: \{gcj.lng}, \{gcj.lat}")
  println("宜昌 BD-09（百度）: \{bd.lng}, \{bd.lat}")
  let zone = @projection.zone3(wgs.lng)
  let cm = @projection.central_meridian3(zone)
  let xy = @projection.gauss_forward(wgs.lng, wgs.lat, cm)
  println("3 度带带号: \{zone}，中央子午线: \{cm}")
  println("高斯平面坐标（CGCS2000）: x=\{xy.x} m, y=\{xy.y} m")
  let (lng2, lat2) = @projection.gauss_inverse(xy, cm)
  println("反算回经纬度: \{lng2}, \{lat2}")
  // 工程平面坐标作业：带号坐标、换带、收敛角、长度变形
  let y_zone = @projection.with_zone_prefix(xy.y, zone)
  println("带号平面坐标: x=\{xy.x} m, y=\{y_zone} m")
  let xy38 = @projection.gauss_rezone(xy, cm, 114.0)
  println("换到 38 带（CM 114）: x=\{xy38.x} m, y=\{xy38.y} m")
  let gamma = @projection.meridian_convergence(wgs.lng, wgs.lat, cm)
  println("子午线收敛角: \{gamma} 度")
  let ppm = (@projection.combined_scale_factor(wgs.lng, wgs.lat, cm, 100.0) - 1.0) * 1000000.0
  println("高程 100m 综合长度变形: \{ppm} ppm")
  let d = @distance.vincenty_m(wgs.lng, wgs.lat, 114.3055, 30.5928) // 宜昌->武汉
  println("宜昌到武汉大地线距离: \{d / 1000.0} km")
}
