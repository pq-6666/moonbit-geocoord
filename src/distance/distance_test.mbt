///|
fn close(a : Double, b : Double, tol : Double) -> Bool {
  (a - b).abs() < tol
}

///|
/// 参考值：北京天安门 -> 上海人民广场，Haversine 独立计算。
test "haversine 北京到上海" {
  let d = @distance.haversine_m(116.397428, 39.90923, 121.473701, 31.230416)
  assert_true(close(d, 1068194.0693290655, 0.01))
}

///|
/// Vincenty 1975 论文经典算例：Flinders Peak -> Buninyong，
/// 大地线长 54972.271 m。
test "vincenty 论文算例" {
  let d = @distance.vincenty_m(
    144.4248678889, -37.9510334167, 143.9264955278, -37.6528211389,
  )
  assert_true(close(d, 54972.271, 0.01))
}

///|
test "vincenty 与 haversine 量级一致" {
  let v = @distance.vincenty_m(116.397428, 39.90923, 121.473701, 31.230416)
  let h = @distance.haversine_m(116.397428, 39.90923, 121.473701, 31.230416)
  // 椭球与球面模型差异应在 0.5% 以内
  assert_true(close(v, h, h * 0.005))
}

///|
test "同一点距离为零" {
  assert_true(
    close(
      @distance.vincenty_m(111.2865, 30.6919, 111.2865, 30.6919),
      0.0,
      1.0e-9,
    ),
  )
  assert_true(
    close(
      @distance.haversine_m(111.2865, 30.6919, 111.2865, 30.6919),
      0.0,
      1.0e-9,
    ),
  )
}

///|
test "初始方位角：正北为 0，正东为 90" {
  assert_true(
    close(@distance.initial_bearing_deg(116.0, 39.0, 116.0, 40.0), 0.0, 1.0e-9),
  )
  assert_true(
    close(@distance.initial_bearing_deg(116.0, 0.0, 117.0, 0.0), 90.0, 1.0e-9),
  )
}
