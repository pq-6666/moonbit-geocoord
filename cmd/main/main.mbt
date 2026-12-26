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
  let d = @distance.vincenty_m(wgs.lng, wgs.lat, 114.3055, 30.5928) // 宜昌->武汉
  println("宜昌到武汉大地线距离: \{d / 1000.0} km")
}
