
# Certified PH gains in the finite binary64 domain.
.ph_binary64 <- function() {
  eps <- .Machine$double.eps
  tiny <- .Machine$double.xmin * eps
  .Machine$double.base == 2L && .Machine$double.digits == 53L &&
    .Machine$double.rounding == 5L && tiny > 0 && tiny + tiny > tiny &&
    1 + eps/2 == 1 && (1 + eps) + eps/2 == 1 + 2*eps
}
.ph_certified_step <- local({
  iv <- function(x) .ph_iv(x)
  sub <- function(x,i) .ph_iv_subset(x,i)
  add <- function(x,y) .ph_iv_add(x,y)
  mul <- function(x,y) .ph_iv_mul(x,y)
  neg <- function(x) .ph_iv_minus(x)
  hull <- function(lo,hi) .ph_iv_hull(lo,hi)
  inv <- function(x) .ph_iv_inverse(x)
  exp_iv <- function(x) .ph_iv_exp(x)
  none <- c(lower = NA_real_, upper = NA_real_)
  interval <- function(x) {
    if (!all(is.finite(c(x$lo,x$hi))) || any(x$lo > x$hi)) stop("Interval out of domain")
    x
  }
  minus <- function(x,y) {
    out <- hull(x-y,x-y)
    same <- x == y
    out$lo[same] <- out$hi[same] <- 0
    interval(out)
  }
  pair_sum <- function(x) {
    if (!length(x$lo)) return(iv(0))
    while (length(x$lo) > 1L) {
      n <- length(x$lo)
      j <- seq.int(1L,n-1L,by=2L)
      pairs <- add(sub(x,j),sub(x,j+1L))
      if (n %% 2L) {
        pairs$lo <- c(pairs$lo,x$lo[n])
        pairs$hi <- c(pairs$hi,x$hi[n])
      }
      x <- interval(pairs)
    }
    interval(x)
  }
  dot <- function(x, par) {
    out <- iv(rep(0,nrow(x)))
    for (j in seq_len(ncol(x))) {
      a <- sub(par,j)
      if (a$lo == 0 && a$hi == 0) next
      out <- interval(add(out,mul(iv(x[,j]),a)))
    }
    out
  }
  parts <- function(p,x) {
    pref <- iv(0)
    for (j in seq_along(x$lo)) {
      last <- j+1L
      z <- add(sub(pref,j),sub(x,j))
      pref$lo[last] <- z$lo
      pref$hi[last] <- z$hi
    }
    w <- p$windows
    d <- sub(x,w$upper)
    for (j in which(w$upper-w$lower > 1L)) {
      z <- pair_sum(sub(x,seq.int(w$lower[j]+1L,w$upper[j])))
      d$lo[j] <- z$lo
      d$hi[j] <- z$hi
    }
    list(prefix=interval(sub(pref,p$lower+1L)),
         window=interval(sub(d,p$window_index[p$interval_rows])))
  }
  positive_endpoint <- function(t) interval(.ph_expm1_bound(t))
  expm1_endpoint <- function(t) {
    v <- positive_endpoint(abs(t))
    j <- which(t<0)
    if (length(j)) {
      n <- sub(v,j)
      r <- neg(mul(n,inv(add(iv(1),n))))
      v$lo[j] <- r$lo
      v$hi[j] <- r$hi
    }
    j <- t == 0
    v$lo[j] <- v$hi[j] <- 0
    interval(v)
  }
  expm1_iv <- function(t) {
    interval(list(lo=expm1_endpoint(t$lo)$lo,hi=expm1_endpoint(t$hi)$hi))
  }
  # For |x| <= 1/8, the signed remainder of x-x^2/2 has
  # absolute value at most |x|^3/[3(1-|x|)] <= |x|^3/2.
  log1p_iv <- function(x) {
    radius <- pmax(abs(x$lo),abs(x$hi))
    if (any(radius>1/8)) stop("Log remainder outside domain")
    quadratic <- add(x,neg(mul(iv(.5),mul(x,x))))
    r <- iv(radius)
    remainder <- mul(iv(.5),mul(r,mul(r,r)))$hi
    interval(add(quadratic,list(lo=-remainder,hi=remainder)))
  }
  # Enclosures that depend only on the problem and the reference iterate.
  # Each operation is elementwise, so the result does not depend on any
  # proposal and recomputation returns the same binary64 values.
  reference_terms <- function(p,old_a,old_b) {
    eta0 <- dot(p$z,iv(old_b))
    h0 <- parts(p,iv(old_a))
    list(h0=h0,u0=interval(exp_iv(eta0)))
  }
  points <- function(p,old_a,old_b,new_a,new_b,reference) {
    i <- p$interval_rows
    change_eta <- dot(p$z,minus(new_b,old_b))
    same_beta <- all(old_b==new_b)
    same_base <- all(old_a==new_a)
    d <- if (same_base) {
      list(prefix=iv(rep(0,nrow(p$z))),window=iv(rep(0,length(i))))
    } else parts(p,minus(new_a,old_a))
    r <- reference()
    h0 <- r$h0
    h1 <- if (same_base) h0 else parts(p,iv(new_a))
    u0 <- r$u0
    list(i=i,d=d,h0=h0,h1=h1,u0=u0,shift=change_eta,same_beta=same_beta)
  }
  direct_enclosure <- function(q) {
    relative <- if (q$same_beta) iv(rep(0,length(q$u0$lo))) else expm1_iv(q$shift)
    delta_a <- mul(q$u0,add(q$d$prefix,mul(relative,q$h1$prefix)))
    base <- pair_sum(neg(delta_a))
    if (!length(q$i)) return(base)
    i <- q$i
    u <- sub(q$u0,i)
    old_b <- mul(u,q$h0$window)
    delta_b <- mul(u,add(q$d$window,mul(sub(relative,i),q$h1$window)))
    ratio <- mul(neg(expm1_iv(neg(delta_b))),inv(expm1_iv(old_b)))
    interval(add(base,pair_sum(log1p_iv(ratio))))
  }
  certify <- function(p,old_a,old_b,new_a,new_b,
                      reference=function() reference_terms(p,old_a,old_b)) {
    if (!.ph_binary64() || any(!is.finite(c(old_a,old_b,new_a,new_b))) ||
        any(c(old_a,new_a)<0)) return(none)
    same_base <- all(old_a==new_a)
    same_beta <- all(old_b==new_b)
    if (same_base && same_beta) return(c(lower=0,upper=0))
    if (!(same_base || same_beta)) return(none)
    tryCatch({
      q <- points(p,old_a,old_b,new_a,new_b,reference)
      bounds <- direct_enclosure(q)
      lower <- bounds$lo
      upper <- bounds$hi
      if (length(lower) != 1L || length(upper) != 1L || lower > upper) stop("Inconsistent enclosure")
      stats::setNames(c(unname(lower),unname(upper)), c("lower","upper"))
    },error=function(e) none)
  }
  # One session per block update. The reference enclosures are computed at
  # the first proposal that needs a certificate and reused only while the
  # problem and both reference vectors are bitwise identical to the key.
  # A failed computation is not stored.
  session <- function() {
    key <- NULL
    value <- NULL
    function(p,old_a,old_b,new_a,new_b) {
      certify(p,old_a,old_b,new_a,new_b,reference=function() {
        current <- list(p,old_a,old_b)
        if (is.null(key) || !identical(key,current,num.eq=FALSE)) {
          key <<- NULL
          value <<- reference_terms(p,old_a,old_b)
          key <<- current
        }
        value
      })
    }
  }
  list(step=function(p,old_a,old_b,new_a,new_b) certify(p,old_a,old_b,new_a,new_b),
       session=session)
})
.ph_certified_step_session <- .ph_certified_step$session
.ph_certified_step <- .ph_certified_step$step

# This selects an evaluator; it does not relax the acceptance threshold.
.ph_gain_requires_certificate <- function(problem, original, proposal) {
  scale <- 4 * (nrow(problem$z) + 2) * .Machine$double.eps *
    max(1, abs(original), abs(proposal))
  abs(proposal - original) <= scale
}
