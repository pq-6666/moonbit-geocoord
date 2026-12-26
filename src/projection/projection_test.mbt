///|
fn close(a : Double, b : Double, tol : Double) -> Bool {
  (a - b).abs() < tol
}

///|
test "分带与中央子午线" {
  // 北京 116.397428E：6 度带 20 带（CM 117），3 度带 39 带（CM 117）
  assert_eq(@projection.zone6(116.397428), 20)
  assert_eq(@projection.zone3(116.397428), 39)
  assert_true(close(@projection.central_meridian6(20), 117.0, 1.0e-12))
  assert_true(close(@projection.central_meridian3(39), 117.0, 1.0e-12))
  // 宜昌 111.2865E：6 度带 19 带（CM 111），3 度带 37 带（CM 111）
  assert_eq(@projection.zone6(111.2865), 19)
  assert_eq(@projection.zone3(111.2865), 37)
}

///|
/// 参考值：天安门 (116.397428, 39.90923)，CGCS2000，CM=117，
/// 由标准高斯正算级数独立计算。
test "高斯正算参考值" {
  let p = @projection.gauss_forward(116.397428, 39.90923, 117.0)
  assert_true(close(p.x, 4419624.324896235, 0.001))
  assert_true(close(p.y, 448475.815064361, 0.001))
}

///|
test "高斯正反算往返一致性" {
  let points = [
    (116.397428, 39.90923, 117.0), // 北京
    (111.2865, 30.6919, 111.0), // 宜昌
    (121.473701, 31.230416, 123.0), // 上海，6 度带 21 带
    (87.6168, 43.8256, 87.0), // 乌鲁木齐
    (113.264385, 23.129112, 114.0), // 广州，3 度带 38 带
  ]
  for pt in points {
    let (lng, lat, cm) = pt
    let xy = @projection.gauss_forward(lng, lat, cm)
    let (lng2, lat2) = @projection.gauss_inverse(xy, cm)
    assert_true(close(lng2, lng, 1.0e-8))
    assert_true(close(lat2, lat, 1.0e-8))
  }
}

///|
test "中央子午线上 y 为假东 500km" {
  let p = @projection.gauss_forward(117.0, 39.90923, 117.0)
  assert_true(close(p.y, 500000.0, 1.0e-6))
}
