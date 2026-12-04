# Models shared by the #1496 adjoint tests
# an eta-free tka and a power covariate wtcl written in non-mu form: the structural thetas
# the adjoint differentiates
.adjModTh <- function() {
  ini({
    tka <- 0.3; tcl <- 1.1; tv <- 3.3; wtcl <- 0.5
    eta.cl ~ 0.3; eta.v ~ 0.1
    add.sd <- 0.8
  })
  model({
    ka <- exp(tka)
    cl <- exp(tcl + eta.cl) * (WT / 70)^wtcl
    v <- exp(tv + eta.v)
    d/dt(depot) <- -ka * depot
    d/dt(center) <- ka * depot - cl / v * center
    cp <- center / v
    cp ~ add(add.sd)
  })
}
# expr's value (f) and its messages (msg), muffled
.withMsgs <- function(expr) {
  msg <- character(0)
  f <- withCallingHandlers(expr, message = function(m) {
    msg <<- c(msg, conditionMessage(m))
    invokeRestart("muffleMessage")
  })
  list(f = f, msg = msg)
}
