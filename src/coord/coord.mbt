///|
/// WGS84 / GCJ-02 / BD-09 坐标互转。
///
/// 算法来源：GCJ-02 偏移采用公开的近似算法（Krasovsky 1940 椭球参数
/// a = 6378245.0, ee = 0.00669342162296594323，社区广泛流传的
/// eviltransform / coordtransform 同源公式）；BD-09 在 GCJ-02 基础上
/// 做极坐标偏移。GCJ-02 逆变换无解析解，用迭代法求解，精度约 1e-9 度。
/// 注意：GCJ-02/BD-09 为近似偏移，适用于地图展示与数据对齐，
/// 不可替代测绘级坐标转换成果。

///|
/// 经纬度坐标，单位：度。lng 为经度（东正），lat 为纬度（北正）。
pub(all) struct LngLat {
  lng : Double
  lat : Double
}

///|
const A : Double = 6378245.0

///|
const EE : Double = 0.00669342162296594323

///|
const X_PI : Double = 52.35987755982988 // PI * 3000 / 180

///|
/// 判断坐标是否在中国大陆 GCJ-02 偏移范围之外（境外不偏移）。
pub fn out_of_china(p : LngLat) -> Bool {
  p.lng < 72.004 || p.lng > 137.8347 || p.lat < 0.8293 || p.lat > 55.8271
}

///|
fn transform_lat(x : Double, y : Double) -> Double {
  let mut ret = -100.0 +
    2.0 * x +
    3.0 * y +
    0.2 * y * y +
    0.1 * x * y +
    0.2 * sqrt(abs(x))
  ret = ret +
    (
      20.0 * @math.sin(6.0 * x * @math.PI) +
      20.0 * @math.sin(2.0 * x * @math.PI)
    ) *
    2.0 /
    3.0
  ret = ret +
    (20.0 * @math.sin(y * @math.PI) + 40.0 * @math.sin(y / 3.0 * @math.PI)) *
    2.0 /
    3.0
  ret = ret +
    (
      160.0 * @math.sin(y / 12.0 * @math.PI) +
      320.0 * @math.sin(y * @math.PI / 30.0)
    ) *
    2.0 /
    3.0
  ret
}

///|
fn transform_lng(x : Double, y : Double) -> Double {
  let mut ret = 300.0 +
    x +
    2.0 * y +
    0.1 * x * x +
    0.1 * x * y +
    0.1 * sqrt(abs(x))
  ret = ret +
    (
      20.0 * @math.sin(6.0 * x * @math.PI) +
      20.0 * @math.sin(2.0 * x * @math.PI)
    ) *
    2.0 /
    3.0
  ret = ret +
    (20.0 * @math.sin(x * @math.PI) + 40.0 * @math.sin(x / 3.0 * @math.PI)) *
    2.0 /
    3.0
  ret = ret +
    (
      150.0 * @math.sin(x / 12.0 * @math.PI) +
      300.0 * @math.sin(x / 30.0 * @math.PI)
    ) *
    2.0 /
    3.0
  ret
}

///|
/// WGS84 -> GCJ-02（火星坐标系，高德/腾讯地图）。
pub fn wgs84_to_gcj02(p : LngLat) -> LngLat {
  if out_of_china(p) {
    return p
  }
  let dlat0 = transform_lat(p.lng - 105.0, p.lat - 35.0)
  let dlng0 = transform_lng(p.lng - 105.0, p.lat - 35.0)
  let rad_lat = p.lat / 180.0 * @math.PI
  let magic = 1.0 - EE * @math.sin(rad_lat) * @math.sin(rad_lat)
  let sqrt_magic = sqrt(magic)
  let dlat = dlat0 * 180.0 / (A * (1.0 - EE) / (magic * sqrt_magic) * @math.PI)
  let dlng = dlng0 * 180.0 / (A / sqrt_magic * @math.cos(rad_lat) * @math.PI)
  { lng: p.lng + dlng, lat: p.lat + dlat, }
}

///|
/// GCJ-02 -> WGS84，迭代求解（不动点迭代，收敛阈值 1e-10 度）。
pub fn gcj02_to_wgs84(p : LngLat) -> LngLat {
  if out_of_china(p) {
    return p
  }
  let mut guess = p
  for _ in 0..<10 {
    let converted = wgs84_to_gcj02(guess)
    let dlng = p.lng - converted.lng
    let dlat = p.lat - converted.lat
    guess = { lng: guess.lng + dlng, lat: guess.lat + dlat, }
    if abs(dlng) < 1.0e-10 && abs(dlat) < 1.0e-10 {
      break
    }
  }
  guess
}

///|
/// GCJ-02 -> BD-09（百度坐标系）。
pub fn gcj02_to_bd09(p : LngLat) -> LngLat {
  let z = sqrt(p.lng * p.lng + p.lat * p.lat) +
    0.00002 * @math.sin(p.lat * X_PI)
  let theta = @math.atan2(p.lat, p.lng) + 0.000003 * @math.cos(p.lng * X_PI)
  { lng: z * @math.cos(theta) + 0.0065, lat: z * @math.sin(theta) + 0.006, }
}

///|
/// BD-09 -> GCJ-02（近似逆变换，误差约 1e-6 度量级）。
pub fn bd09_to_gcj02(p : LngLat) -> LngLat {
  let x = p.lng - 0.0065
  let y = p.lat - 0.006
  let z = sqrt(x * x + y * y) - 0.00002 * @math.sin(y * X_PI)
  let theta = @math.atan2(y, x) - 0.000003 * @math.cos(x * X_PI)
  { lng: z * @math.cos(theta), lat: z * @math.sin(theta), }
}

///|
/// WGS84 -> BD-09。
pub fn wgs84_to_bd09(p : LngLat) -> LngLat {
  gcj02_to_bd09(wgs84_to_gcj02(p))
}

///|
/// BD-09 -> WGS84。
pub fn bd09_to_wgs84(p : LngLat) -> LngLat {
  gcj02_to_wgs84(bd09_to_gcj02(p))
}

///|
fn sqrt(x : Double) -> Double {
  x.sqrt()
}

///|
fn abs(x : Double) -> Double {
  x.abs()
}
