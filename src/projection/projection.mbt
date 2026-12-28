///|
/// 高斯-克吕格投影正反算（CGCS2000 椭球）。
///
/// 公式来源：《大地测量学》高斯投影正算/反算级数展开（子午线弧长
/// 级数至 e^8 项，正算至 l^6 项、反算至 y^6 项），带内精度毫米级。
/// CGCS2000 椭球参数：a = 6378137.0 m，f = 1/298.257222101，
/// 与 WGS84 椭球差异在毫米量级，工程应用可互通。
/// 平面坐标约定：x 为北向（子午线弧长方向），y 为东向，
/// y 已加 500 km 假东偏移（不含带号前缀）。

///|
const A : Double = 6378137.0

///|
const F : Double = 1.0 / 298.257222101

///|
fn e2() -> Double {
  2.0 * F - F * F
}

///|
/// 高斯平面坐标（米）。
pub(all) struct GaussPoint {
  x : Double // 北向坐标
  y : Double // 东向坐标（含 500km 假东）
}

///|
/// 6 度带带号：中央子午线 = 6 * n - 3。
pub fn zone6(lng : Double) -> Int32 {
  (lng / 6.0).to_int() + 1
}

///|
/// 3 度带带号：中央子午线 = 3 * n。
pub fn zone3(lng : Double) -> Int32 {
  ((lng + 1.5) / 3.0).to_int()
}

///|
pub fn central_meridian6(zone : Int32) -> Double {
  6.0 * zone.to_double() - 3.0
}

///|
pub fn central_meridian3(zone : Int32) -> Double {
  3.0 * zone.to_double()
}

///|
fn deg2rad(d : Double) -> Double {
  d * @math.PI / 180.0
}

///|
fn rad2deg(r : Double) -> Double {
  r * 180.0 / @math.PI
}

///|
/// 子午线弧长（赤道至纬度 B，弧度）。
fn meridian_arc(b : Double) -> Double {
  let e = e2()
  let e4 = e * e
  let e6 = e4 * e
  let e8 = e4 * e4
  let m0 = 1.0 +
    3.0 * e / 4.0 +
    45.0 * e4 / 64.0 +
    175.0 * e6 / 256.0 +
    11025.0 * e8 / 16384.0
  let m2 = 3.0 * e / 4.0 +
    15.0 * e4 / 16.0 +
    525.0 * e6 / 512.0 +
    2205.0 * e8 / 2048.0
  let m4 = 15.0 * e4 / 64.0 + 105.0 * e6 / 256.0 + 2205.0 * e8 / 4096.0
  let m6 = 35.0 * e6 / 512.0 + 315.0 * e8 / 2048.0
  A *
  (1.0 - e) *
  (
    m0 * b -
    m2 / 2.0 * @math.sin(2.0 * b) +
    m4 / 4.0 * @math.sin(4.0 * b) -
    m6 / 6.0 * @math.sin(6.0 * b)
  )
}

///|
/// 高斯正算：经纬度（度）+ 中央子午线（度）-> 平面坐标（米）。
pub fn gauss_forward(lng : Double, lat : Double, cm : Double) -> GaussPoint {
  let e = e2()
  let ep2 = e / (1.0 - e)
  let b = deg2rad(lat)
  let l = deg2rad(lng - cm)
  let s = @math.sin(b)
  let c = @math.cos(b)
  let t = @math.tan(b)
  let n = A / (1.0 - e * s * s).sqrt()
  let eta2 = ep2 * c * c
  let l2 = l * l
  let x = meridian_arc(b) +
    n * s * c * l2 / 2.0 +
    n *
    s *
    c *
    c *
    c *
    (5.0 - t * t + 9.0 * eta2 + 4.0 * eta2 * eta2) *
    l2 *
    l2 /
    24.0 +
    n *
    s *
    c *
    c *
    c *
    c *
    c *
    (61.0 - 58.0 * t * t + t * t * t * t) *
    l2 *
    l2 *
    l2 /
    720.0
  let y = n * c * l +
    n * c * c * c * (1.0 - t * t + eta2) * l * l2 / 6.0 +
    n *
    c *
    c *
    c *
    c *
    c *
    (5.0 - 18.0 * t * t + t * t * t * t + 14.0 * eta2 - 58.0 * eta2 * t * t) *
    l *
    l2 *
    l2 /
    120.0
  { x, y: y + 500000.0, }
}

///|
/// 底点纬度：由子午线弧长反解纬度（迭代）。
fn footpoint_latitude(x : Double) -> Double {
  let mut b = x / (A * (1.0 - e2()))
  for _ in 0..<10 {
    let diff = x - meridian_arc(b)
    // 子午圈曲率半径
    let s = @math.sin(b)
    let m = A *
      (1.0 - e2()) /
      ((1.0 - e2() * s * s) * (1.0 - e2() * s * s).sqrt())
    b = b + diff / m
    if diff.abs() < 1.0e-9 {
      break
    }
  }
  b
}

///|
/// 高斯反算：平面坐标（米）+ 中央子午线（度）-> (经度, 纬度)，单位度。
pub fn gauss_inverse(p : GaussPoint, cm : Double) -> (Double, Double) {
  let e = e2()
  let ep2 = e / (1.0 - e)
  let bf = footpoint_latitude(p.x)
  let s = @math.sin(bf)
  let c = @math.cos(bf)
  let t = @math.tan(bf)
  let nf = A / (1.0 - e * s * s).sqrt()
  let mf = A * (1.0 - e) / ((1.0 - e * s * s) * (1.0 - e * s * s).sqrt())
  let eta2 = ep2 * c * c
  let y = p.y - 500000.0
  let y2 = y * y
  let lat = bf -
    t * y2 / (2.0 * mf * nf) +
    t *
    (5.0 + 3.0 * t * t + eta2 - 9.0 * eta2 * t * t) *
    y2 *
    y2 /
    (24.0 * mf * nf * nf * nf) -
    t *
    (61.0 + 90.0 * t * t + 45.0 * t * t * t * t) *
    y2 *
    y2 *
    y2 /
    (720.0 * mf * nf * nf * nf * nf * nf)
  let lng = cm +
    rad2deg(
      y / (nf * c) -
      (1.0 + 2.0 * t * t + eta2) * y * y2 / (6.0 * nf * nf * nf * c) +
      (
        5.0 +
        28.0 * t * t +
        24.0 * t * t * t * t +
        6.0 * eta2 +
        8.0 * eta2 * t * t
      ) *
      y *
      y2 *
      y2 /
      (120.0 * nf * nf * nf * nf * nf * c),
    )
  (lng, rad2deg(lat))
}

///|
/// 工程平面坐标作业层：国内测绘/国土/工程图纸交付的平面坐标通常
/// 带带号前缀（如 3 度带 37 带 y=37527449.602），跨带工程还要换带，
/// 放样与边长改化需要子午线收敛角与长度变形。通用 CRS 引擎
/// （EPSG/WKT 解析）与椭球测地线库不提供这层带号坐标作业流程，
/// 本模块直接按国内工程习惯补齐。

///|
/// 给不含带号的 y 加带号前缀：527449.602 + 37 带 -> 37527449.602。
pub fn with_zone_prefix(y : Double, zone : Int32) -> Double {
  zone.to_double() * 1000000.0 + y
}

///|
/// 剥离 y 的带号前缀，返回 (带号, 不含带号的 y)。
/// y 小于 1000000 时视为本无带号，带号返回 0。
pub fn strip_zone_prefix(y : Double) -> (Int32, Double) {
  if y < 1000000.0 {
    (0, y)
  } else {
    let zone = (y / 1000000.0).to_int()
    (zone, y - zone.to_double() * 1000000.0)
  }
}

///|
/// 高斯换带：平面坐标由中央子午线 cm_from 换算到 cm_to
/// （如相邻 3 度带之间、或任意中央子午线工程坐标系）。
/// 输入输出 y 均不含带号、含 500km 假东。
pub fn gauss_rezone(p : GaussPoint, cm_from : Double, cm_to : Double) -> GaussPoint {
  let (lng, lat) = gauss_inverse(p, cm_from)
  gauss_forward(lng, lat, cm_to)
}

///|
/// 子午线收敛角（度）：真北方向与坐标北方向的夹角，
/// 中央子午线以东为正。公式为《大地测量学》收敛角级数至 l^3 项。
pub fn meridian_convergence(lng : Double, lat : Double, cm : Double) -> Double {
  let e = e2()
  let ep2 = e / (1.0 - e)
  let b = deg2rad(lat)
  let l = deg2rad(lng - cm)
  let s = @math.sin(b)
  let c = @math.cos(b)
  let eta2 = ep2 * c * c
  rad2deg(
    l * s + l * l * l / 3.0 * s * c * c * (1.0 + 3.0 * eta2 + 2.0 * eta2 * eta2),
  )
}

///|
/// 高斯投影长度比（比例因子）：平面边长 = 地面边长 * 长度比，
/// 中央子午线上为 1，离中央子午线越远越大。
pub fn scale_factor(lng : Double, lat : Double, cm : Double) -> Double {
  let e = e2()
  let ep2 = e / (1.0 - e)
  let b = deg2rad(lat)
  let l = deg2rad(lng - cm)
  let c = @math.cos(b)
  let t = @math.tan(b)
  let eta2 = ep2 * c * c
  let l2 = l * l
  1.0 +
  l2 / 2.0 * c * c * (1.0 + eta2) +
  l2 * l2 / 24.0 * c * c * c * c * (5.0 - 4.0 * t * t)
}

///|
/// 综合长度变形比：投影长度比叠加高程归化（地面高程 height 米处
/// 边长归算到椭球面按 R/(R+H) 缩短），工程放样边长改化用。
/// 返回值减 1 即变形量，乘 1e6 为 ppm。
pub fn combined_scale_factor(
  lng : Double,
  lat : Double,
  cm : Double,
  height : Double,
) -> Double {
  let r = 6371008.8 // 平均地球半径（米）
  scale_factor(lng, lat, cm) * r / (r + height)
}
