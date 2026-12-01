# Helpers for the target-factory tests: find a target by name, and evaluate
# its generated command with the upstream targets bound to test values, as
# targets would when running it.
target_names <- function(steps) {
  vapply(steps, function(t) t$settings$name, character(1))
}

get_target <- function(steps, name) {
  i <- which(target_names(steps) == name)
  if (length(i) != 1L) stop("no single target named ", name)
  steps[[i]]
}

run_command <- function(target, ...) {
  env <- list2env(list(...), parent = globalenv())
  eval(target$command$expr, envir = env)
}

identity_mock <- function(x, ...) x
