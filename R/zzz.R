#' Module descriptor for `jaspCircularNg` (discovered by `jaspNg`).
#' @export
MODULE <- jaspNg::jasp_module(
  name     = "jaspCircularNg",
  version  = "0.1.0",
  analyses = list(
    CircularStatisticsDescriptives        = CircularStatisticsDescriptives,
    CircularStatisticsOneSampleTests      = CircularStatisticsOneSampleTests,
    CircularStatisticsMultipleSampleTests = CircularStatisticsMultipleSampleTests
  )
)

.onLoad <- function(libname, pkgname) {
  jaspNg::jasp_bind_package_metadata(asNamespace(pkgname), pkgname)
}
