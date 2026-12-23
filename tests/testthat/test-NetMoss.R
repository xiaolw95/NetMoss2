test_that("NetMoss accepts the packaged example and keeps the public structure", {
  data(testData)
  nodes_result <- NetMoss(case_dir = mydata[[1]],
                         control_dir = mydata[[2]],
                         net_case_dir = mydata[[3]],
                         net_control_dir = mydata[[4]])
  expect_length(nodes_result, 5)
  expect_s3_class(nodes_result[[1]], "data.frame")
  expect_equal(dimnames(nodes_result[[2]]), dimnames(nodes_result[[3]]))
  expect_true(all(is.finite(nodes_result[[2]])))
})
