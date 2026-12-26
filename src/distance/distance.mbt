///|
/// 大地线距离：Haversine（球面近似）与 Vincenty 反解（WGS84 椭球）。
///
/// 公式来源：Haversine 公式（平均地球半径 6371008.8 m）；
/// Vincenty (1975) "Direct and inverse solutions of geodesics on the
/// ellipsoid with application of nested equations"，WGS84 椭球
/// a = 6378137.0 m, f = 1/298.257223563。Vincenty 对近对跖点可能
/// 不收敛，此时回退到 Haversine 结果。

///|
const EARTH_R : Double = 6371008.8

///|
fn deg2rad(d : Double) -> Double {
  d * @math.PI / 180.0
}

///|
/// Haversine 球面距离（米）。参数为 (经度, 纬度)，单位度。
pub fn haversine_m(
  lng1 : Double,
  lat1 : Double,
  lng2 : Double,
  lat2 : Double,
) -> Double {
  let p1 = deg2rad(lat1)
  let p2 = deg2rad(lat2)
  let dp = deg2rad(lat2 - lat1)
  let dl = deg2rad(lng2 - lng1)
  let h = @math.sin(dp / 2.0) * @math.sin(dp / 2.0) +
    @math.cos(p1) * @math.cos(p2) * @math.sin(dl / 2.0) * @math.sin(dl / 2.0)
  2.0 * EARTH_R * @math.asin(h.sqrt())
}

///|
/// Vincenty 椭球大地线距离（米），WGS84 椭球。参数为 (经度, 纬度)，单位度。
pub fn vincenty_m(
  lng1 : Double,
  lat1 : Double,
  lng2 : Double,
  lat2 : Double,
) -> Double {
  let a = 6378137.0
  let f = 1.0 / 298.257223563
  let b = a * (1.0 - f)
  let l = deg2rad(lng2 - lng1)
  let u1 = @math.atan((1.0 - f) * @math.tan(deg2rad(lat1)))
  let u2 = @math.atan((1.0 - f) * @math.tan(deg2rad(lat2)))
  let sin_u1 = @math.sin(u1)
  let cos_u1 = @math.cos(u1)
  let sin_u2 = @math.sin(u2)
  let cos_u2 = @math.cos(u2)
  let mut lambda = l
  let mut sin_sigma = 0.0
  let mut cos_sigma = 0.0
  let mut sigma = 0.0
  let mut cos_sq_alpha = 0.0
  let mut cos2_sigma_m = 0.0
  let mut converged = false
  for _ in 0..<200 {
    let sin_lambda = @math.sin(lambda)
    let cos_lambda = @math.cos(lambda)
    let t1 = cos_u2 * sin_lambda
    let t2 = cos_u1 * sin_u2 - sin_u1 * cos_u2 * cos_lambda
    sin_sigma = (t1 * t1 + t2 * t2).sqrt()
    if sin_sigma == 0.0 {
      return 0.0 // 同一点
    }
    cos_sigma = sin_u1 * sin_u2 + cos_u1 * cos_u2 * cos_lambda
    sigma = @math.atan2(sin_sigma, cos_sigma)
    let sin_alpha = cos_u1 * cos_u2 * sin_lambda / sin_sigma
    cos_sq_alpha = 1.0 - sin_alpha * sin_alpha
    cos2_sigma_m = if cos_sq_alpha == 0.0 {
      0.0
    } else {
      cos_sigma - 2.0 * sin_u1 * sin_u2 / cos_sq_alpha
    }
    let c = f / 16.0 * cos_sq_alpha * (4.0 + f * (4.0 - 3.0 * cos_sq_alpha))
    let lambda_prev = lambda
    lambda = l +
      (1.0 - c) *
      f *
      sin_alpha *
      (
        sigma +
        c *
        sin_sigma *
        (
          cos2_sigma_m +
          c * cos_sigma * (-1.0 + 2.0 * cos2_sigma_m * cos2_sigma_m)
        )
      )
    if (lambda - lambda_prev).abs() < 1.0e-12 {
      converged = true
      break
    }
  }
  if !converged {
    return haversine_m(lng1, lat1, lng2, lat2)
  }
  let u_sq = cos_sq_alpha * (a * a - b * b) / (b * b)
  let big_a = 1.0 +
    u_sq / 16384.0 * (4096.0 + u_sq * (-768.0 + u_sq * (320.0 - 175.0 * u_sq)))
  let big_b = u_sq /
    1024.0 *
    (256.0 + u_sq * (-128.0 + u_sq * (74.0 - 47.0 * u_sq)))
  let delta_sigma = big_b *
    sin_sigma *
    (
      cos2_sigma_m +
      big_b /
      4.0 *
      (
        cos_sigma * (-1.0 + 2.0 * cos2_sigma_m * cos2_sigma_m) -
        big_b /
        6.0 *
        cos2_sigma_m *
        (-3.0 + 4.0 * sin_sigma * sin_sigma) *
        (-3.0 + 4.0 * cos2_sigma_m * cos2_sigma_m)
      )
    )
  b * big_a * (sigma - delta_sigma)
}

///|
/// 初始方位角（度，0 = 正北，顺时针）。参数为 (经度, 纬度)，单位度。
pub fn initial_bearing_deg(
  lng1 : Double,
  lat1 : Double,
  lng2 : Double,
  lat2 : Double,
) -> Double {
  let p1 = deg2rad(lat1)
  let p2 = deg2rad(lat2)
  let dl = deg2rad(lng2 - lng1)
  let y = @math.sin(dl) * @math.cos(p2)
  let x = @math.cos(p1) * @math.sin(p2) -
    @math.sin(p1) * @math.cos(p2) * @math.cos(dl)
  let deg = @math.atan2(y, x) * 180.0 / @math.PI
  if deg < 0.0 {
    deg + 360.0
  } else {
    deg
  }
}
