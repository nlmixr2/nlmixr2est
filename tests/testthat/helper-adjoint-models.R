# expr's value (f) and its messages (msg), muffled
.withMsgs <- function(expr) {
  msg <- character(0)
  f <- withCallingHandlers(expr, message = function(m) {
    msg <<- c(msg, conditionMessage(m))
    invokeRestart("muffleMessage")
  })
  list(f = f, msg = msg)
}
