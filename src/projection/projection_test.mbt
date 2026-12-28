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

///|
test "带号前缀加剥往返" {
  // 宜昌 3 度带 37 带：y=527449.602 -> 带号坐标 37527449.602
  let y = @projection.with_zone_prefix(527449.602, 37)
  assert_true(close(y, 37527449.602, 1.0e-6))
  let (zone, plain) = @projection.strip_zone_prefix(y)
  assert_eq(zone, 37)
  assert_true(close(plain, 527449.602, 1.0e-6))
  // 本无带号的 y 原样返回，带号 0
  let (zone0, plain0) = @projection.strip_zone_prefix(527449.602)
  assert_eq(zone0, 0)
  assert_true(close(plain0, 527449.602, 1.0e-9))
}

///|
test "高斯换带与直接正算一致" {
  // 宜昌由 37 带（CM 111）换到 38 带（CM 114），
  // 应与直接以 CM 114 正算一致（毫米级）
  let p37 = @projection.gauss_forward(111.2865, 30.6919, 111.0)
  let p38 = @projection.gauss_rezone(p37, 111.0, 114.0)
  let direct = @projection.gauss_forward(111.2865, 30.6919, 114.0)
  assert_true(close(p38.x, direct.x, 0.001))
  assert_true(close(p38.y, direct.y, 0.001))
  // 换回 37 带应还原
  let back = @projection.gauss_rezone(p38, 114.0, 111.0)
  assert_true(close(back.x, p37.x, 0.001))
  assert_true(close(back.y, p37.y, 0.001))
}

///|
/// 参考值：宜昌 (111.2865, 30.6919)，CM=111，
/// 由收敛角/长度比级数独立计算。
test "子午线收敛角与长度变形" {
  let g = @projection.meridian_convergence(111.2865, 30.6919, 111.0)
  assert_true(close(g, 0.1462366327314828, 1.0e-9))
  // 中央子午线上收敛角为 0、长度比为 1
  assert_true(close(@projection.meridian_convergence(111.0, 30.6919, 111.0), 0.0, 1.0e-12))
  assert_true(close(@projection.scale_factor(111.0, 30.6919, 111.0), 1.0, 1.0e-12))
  let m = @projection.scale_factor(111.2865, 30.6919, 111.0)
  assert_true(close(m, 1.0000092908610636, 1.0e-12))
  // 高程 100m 处综合变形约 -6.41 ppm
  let cm100 = @projection.combined_scale_factor(111.2865, 30.6919, 111.0, 100.0)
  assert_true(close((cm100 - 1.0) * 1000000.0, -6.405139778009605, 1.0e-6))
}
