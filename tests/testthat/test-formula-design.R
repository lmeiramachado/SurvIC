formula_fixture <- function() {
  count <- c(8,10,7,5,5,8,8,9)
  data.frame(L=rep(rep(c(NA_real_,1,2,4),2),count),
             R=rep(rep(c(1,2,4,NA_real_),2),count),
             grade=rep(1:2,each=30), score=rep(1:5,12), absent=NA_real_)
}

test_that("a factor expression retains the categorical comparison and missing-case contract", {
  d <- formula_fixture()
  d$grade[2] <- NA
  d$pre <- factor(d$grade)
  f <- survival::Surv(L,R,type="interval2") ~ factor(grade)
  g <- update(f,.~pre)
  tf <- turnbull_by(f,d)
  tg <- turnbull_by(g,d)
  expect_identical(tf$rows,tg$rows)
  expect_identical(lapply(tf$fits,"[[","mass"),lapply(tg$fits,"[[","mass"))
  expect_no_error(summary(tf))
  for(fun in list(survic_test,survic_pairwise)) {
    a <- fun(f,d,n_perm=9,seed=1)
    b <- fun(g,d,n_perm=9,seed=1)
    expect_identical(a$p.value,b$p.value)
    expect_identical(a$table,b$table)
    expect_identical(as.integer(na.action(a)),2L)
  }
  expect_error(survic_test(update(f,.~log(grade)),d),"categorical column")
})

test_that("PH and AFT predict singleton profiles on fitted bases and coding", {
  d <- formula_fixture()
  d$logged <- log2(d$score)
  d$grp <- factor(d$grade)
  d$scaled <- as.vector(scale(d$score))
  f <- survival::Surv(L,R,type="interval2") ~ log2(score) * factor(grade)
  g <- update(f,.~logged * grp)
  for(fit in list(survic_ph,function(f,d) survic_parametric(f,d,"exponential"))) {
    a <- fit(f,d)
    b <- fit(g,d)
    new <- d[c(5,32),]
    expect_equal(unname(coef(a)),unname(coef(b)),tolerance=1e-7)
    expect_equal(predict(a,new,times=1)$survival,predict(b,new,times=1)$survival)
    for (basis in list(.~I(score^2),.~base::scale(score),.~poly(score,2),.~splines::ns(score,df=2))) {
      z <- fit(update(f,basis),d)
      together <- predict(z,new,times=1)$survival
      expect_equal(predict(z,new[1,,drop=FALSE],times=1)$survival,together[1],tolerance=0)
      bad <- new; bad$score[1] <- NA
      expect_error(predict(z,bad,times=1),"Profile rows: 1")
    }
    a <- fit(update(f,.~scale(score)),d)
    b <- fit(update(f,.~scaled),d)
    expect_equal(predict(a,new,times=1)$survival,predict(b,new,times=1)$survival)
    expect_error(fit(update(f,.~I(scale(score))),d),"direct formula terms")
  }
  model <- survic_ph(update(f,.~scale(score)),d)
  one <- survic_impute(update(f,.~scale(score)),d[5,,drop=FALSE],"ph",
                       representation="step",fit=model)
  expect_true(one$outcomes$imputed)
})

test_that("a missing profile does not unset fitted scaling or contrast coding", {
  d <- formula_fixture()
  d$grade <- factor(d$grade)
  contrasts(d$grade) <- cbind(centered = c(-1, 1))
  d$score[3] <- NA
  f <- survival::Surv(L, R, type = "interval2") ~ base::scale(score) * grade
  rhs <- function(fit) fit(f, d)
  new <- d[c(5, 32), ]
  for (fit in list(survic_ph, function(f, d) survic_parametric(f, d, "exponential"))) {
    model <- rhs(fit)
    expect_identical(as.integer(na.action(model)), 3L)
    raw <- model.frame(f, d, na.action = na.pass)[[2L]]
    d$fixed <- as.vector(raw)
    other <- fit(update(f, . ~ fixed * grade), d)
    new$fixed <- as.vector(raw)[c(5, 32)]
    expect_equal(predict(model, new, times = 1)$survival,
                 predict(other, new, times = 1)$survival, tolerance = 0)
    expect_equal(predict(model, new[1, ], times = 1)$survival,
                 predict(model, new, times = 1)$survival[1L], tolerance = 0)
  }
})
