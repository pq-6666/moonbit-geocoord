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
