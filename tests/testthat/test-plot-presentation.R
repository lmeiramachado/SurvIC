testthat::test_that('automatic origins, explicit windows and ticks use exact axes', {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  for(origin in c(0,-10,10)) {
    x<-turnbull(origin+c(4,48),origin+c(5,60),time_origin=origin)
    for(kind in c('step','linear','bounds')) {
      z<-plot(x,type=kind)
      testthat::expect_identical(z$xlim,c(origin,origin+60))
      testthat::expect_identical(unname(graphics::par('usr')),c(0,1,0,1))
      testthat::expect_equal(z$display$x_ticks$values,seq(origin,origin+60,10),tolerance=0)
      testthat::expect_null(z$display$main); testthat::expect_null(z$display$sub)
      testthat::expect_false(z$display$show_points)
    }
    explicit<-plot(x,xlim=c(origin-7,origin+70))
    testthat::expect_identical(explicit$xlim,c(origin-7,origin+70))
  }
  x<-turnbull(c(-6,1),c(-4,3))
  testthat::expect_identical(plot(x)$xlim,c(-6,3))
  testthat::expect_identical(plot(turnbull(4,60))$xlim,c(4,60))
  z<-plot(turnbull(.02,.08),xlim=c(.01,.09))
  testthat::expect_true(any(z$display$x_ticks$values != floor(z$display$x_ticks$values)))
  for(limits in list(c(-1e308,1e308),c(1,1+.Machine$double.eps),c(0,8*.Machine$double.xmin*.Machine$double.eps))) {
    ticks<-.turnbull_plot_ticks(limits)
    testthat::expect_true(all(is.finite(ticks$values)))
    testthat::expect_true(all(ticks$positions>=0 & ticks$positions<=1))
    testthat::expect_false(anyDuplicated(ticks$labels)>0)
  }
})

testthat::test_that('step jumps are vertical, right continuous and never bridge missing intervals', {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  x<-turnbull(c(4,8),c(5,10),time_origin=0)
  z<-plot(x)
  testthat::expect_identical(z$jumps$time,c(5,10))
  testthat::expect_identical(z$jumps$from,c(1,.5))
  testthat::expect_identical(z$jumps$to,surv_at(x,c(5,10),'step')$survival)
  testthat::expect_true(all(z$segments$y0==z$segments$y1))
  testthat::expect_true(all(z$segments$y0[z$segments$x1<=5]==1))
  testthat::expect_true(all(z$segments$left_closed))
  for(kind in c('linear','bounds')) testthat::expect_equal(nrow(plot(x,type=kind)$jumps),0)
  y<-turnbull(c(1,3),c(1,Inf))
  z<-plot(y,xlim=c(0,8))
  testthat::expect_identical(z$jumps$time,1)
  testthat::expect_true(all(z$jumps$time<3))
  # Right-open finite support: neither missing interiors nor isolated values justify a bridge.
  y<-turnbull(1,3); y$regions$right_closed<-FALSE
  z<-plot(y,xlim=c(0,4))
  testthat::expect_equal(nrow(z$jumps),0)
  testthat::expect_true(nrow(z$undefined_intervals)>0)
})

testthat::test_that('points and titles affect drawing only and preserve graphical parameters', {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  x<-turnbull(c(1,4),c(1,6),time_origin=0)
  before<-serialize(x,NULL)
  for(kind in c('step','linear','bounds')) {
    params<-graphics::par(c('mar','xaxs','yaxs','xpd'))
    a<-plot(x,type=kind); b<-plot(x,type=kind,show_points=TRUE,main='Title',sub='Subtitle',xlab='Months',ylab='S(t)')
    for(nm in setdiff(names(a),'display')) testthat::expect_identical(a[[nm]],b[[nm]])
    testthat::expect_true(b$display$show_points)
    testthat::expect_identical(b$display$main,'Title')
    testthat::expect_identical(b$display$sub,'Subtitle')
    testthat::expect_identical(graphics::par(names(params)),params)
  }
  testthat::expect_identical(serialize(x,NULL),before)
  for(v in list(NA,1,c(TRUE,FALSE),matrix(TRUE))) testthat::expect_error(plot(x,show_points=v),'show_points')
  testthat::expect_error(plot(x,sub=NA_character_),'sub')
  testthat::expect_error(plot(x,sub=c('a','b')),'sub')
})

testthat::test_that('group presentation uses category labels and distinguishable monochrome styles', {
  testthat::skip_if_not_installed('survival')
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  d<-data.frame(L=c(4,20,6,48),R=c(5,25,7,60),g=factor(c('Rad','Rad','RadChem','RadChem')))
  x<-turnbull_by(survival::Surv(L,R,type='interval2')~g,d,time_origin=0)
  for(kind in c('step','linear','bounds')) {
    z<-plot(x,type=kind,col='black')
    testthat::expect_identical(z$xlim,c(0,60))
    testthat::expect_identical(z$display$x_ticks$values,seq(0,60,10))
    testthat::expect_null(z$display$main); testthat::expect_null(z$display$sub)
    testthat::expect_false(any(grepl('g1|g2',z$legend$label)))
    testthat::expect_true(all(grepl('Rad',z$legend$label)))
    testthat::expect_equal(length(unique(z$styles$lty)),if(kind=='bounds')4 else 2)
    for(g in 1:2) testthat::expect_identical(z$plots[[g]],plot(x$fits[[g]],type=kind,xlim=z$xlim))
    p<-plot(x,type=kind,show_points=TRUE,main='Groups',sub='Selected sample')
    testthat::expect_true(p$display$show_points)
    testthat::expect_identical(p$display$sub,'Selected sample')
  }
  testthat::expect_error(plot(x,show_points=NA),'show_points')
  testthat::expect_error(plot(x,sub=1),'sub')
})

testthat::test_that("vertical headroom changes only the drawing scale", {
  testthat::skip_if_not_installed("survival")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  d <- data.frame(L = c(4, 8), R = c(5, 10), group = c("A", "B"))
  fits <- list(turnbull(d$L, d$R, time_origin = 0),
    turnbull_by(survival::Surv(L, R, type = "interval2") ~ group, d, time_origin = 0))
  for (fit in fits) for (type in c("step", "linear", "bounds")) {
    default <- plot(fit, type = type)
    ticks <- default$display$y_ticks
    testthat::expect_identical(default$ylim, c(0, 1.05))
    testthat::expect_identical(ticks$values, seq(0, 1, by = 0.2))
    testthat::expect_equal(tail(ticks$positions, 1), 1 / 1.05)
    testthat::expect_lt(tail(ticks$positions, 1), graphics::par("usr")[4L])
    custom <- plot(fit, type = type, ylim = c(0, 1), axes = FALSE, frame.plot = FALSE)
    testthat::expect_identical(custom$ylim, c(0, 1))
    testthat::expect_identical(custom$display$x_ticks, default$display$x_ticks)
    default_plots <- if (is.null(default$plots)) list(default) else default$plots
    custom_plots <- if (is.null(custom$plots)) list(custom) else custom$plots
    for (i in seq_along(default_plots)) {
      a <- default_plots[[i]]
      b <- custom_plots[[i]]
      testthat::expect_true(any(a$segments$x0 == 0 & a$segments$y0 == 1))
      testthat::expect_lte(max(a$segments$y0, a$segments$y1), 1)
      geometry <- c("evaluations", "segments", "points", "undefined_intervals", "jumps")
      testthat::expect_identical(a[geometry], b[geometry])
    }
  }
})
