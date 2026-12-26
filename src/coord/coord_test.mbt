///|
fn close(a : Double, b : Double, tol : Double) -> Bool {
  (a - b).abs() < tol
}

///|
/// 参考值：天安门 WGS84 (116.397428, 39.90923)，公开算法计算结果。
test "wgs84_to_gcj02 天安门参考值" {
  let gcj = @coord.wgs84_to_gcj02({ lng: 116.397428, lat: 39.90923, })
  assert_true(close(gcj.lng, 116.40367162595768, 1.0e-9))
  assert_true(close(gcj.lat, 39.91063350638631, 1.0e-9))
}

///|
test "wgs84_to_bd09 天安门参考值" {
  let bd = @coord.wgs84_to_bd09({ lng: 116.397428, lat: 39.90923, })
  assert_true(close(bd.lng, 116.41004410170474, 1.0e-9))
  assert_true(close(bd.lat, 39.916972856075134, 1.0e-9))
}

///|
test "gcj02 往返一致性" {
  let p : @coord.LngLat = { lng: 121.473701, lat: 31.230416, } // 上海
  let back = @coord.gcj02_to_wgs84(@coord.wgs84_to_gcj02(p))
  assert_true(close(back.lng, p.lng, 1.0e-8))
  assert_true(close(back.lat, p.lat, 1.0e-8))
}

///|
test "bd09 往返一致性" {
  let p : @coord.LngLat = { lng: 113.264385, lat: 23.129112, } // 广州
  let back = @coord.bd09_to_wgs84(@coord.wgs84_to_bd09(p))
  assert_true(close(back.lng, p.lng, 1.0e-5))
  assert_true(close(back.lat, p.lat, 1.0e-5))
}

///|
test "境外坐标不偏移" {
  let tokyo : @coord.LngLat = { lng: 139.767125, lat: 35.681236, }
  assert_true(@coord.out_of_china(tokyo))
  let gcj = @coord.wgs84_to_gcj02(tokyo)
  assert_true(close(gcj.lng, tokyo.lng, 1.0e-12))
  assert_true(close(gcj.lat, tokyo.lat, 1.0e-12))
}
