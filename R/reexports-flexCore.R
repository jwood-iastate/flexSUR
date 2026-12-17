# Generics of the flexverse suite, defined in flexCore (CORE-00) and
# re-exported so that users of flexSUR never need to attach flexCore.
# flexSUR registers methods for class "fsur" (CORE-02).

#' @importFrom flexCore check_draws
#' @export
flexCore::check_draws

#' @importFrom flexCore eff
#' @export
flexCore::eff

#' @importFrom flexCore smoothest
#' @export
flexCore::smoothest

#' @importFrom flexCore bootstrap_lrtest
#' @export
flexCore::bootstrap_lrtest

#' @importFrom flexCore class_probs
#' @export
flexCore::class_probs

#' @importFrom flexCore component_probs
#' @export
flexCore::component_probs

#' @importFrom flexCore temporal_effects
#' @export
flexCore::temporal_effects

#' @importFrom flexCore temporal_tests
#' @export
flexCore::temporal_tests

#' @importFrom flexCore unit_coefs
#' @export
flexCore::unit_coefs

#' @importFrom flexCore rpar_summary
#' @export
flexCore::rpar_summary

#' @importFrom flexCore tv
#' @export
flexCore::tv
