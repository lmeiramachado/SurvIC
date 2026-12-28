ra_fit <- function(l,r,m,lc=rep(FALSE,length(m)),rc=rep(TRUE,length(m))) {
  x<-turnbull(seq_along(m),seq_along(m))
  x$regions<-data.frame(region=seq_along(m),left=l,right=r,left_closed=lc,right_closed=rc,
    point=l==r & lc & rc,unbounded=!is.finite(l)|!is.finite(r))
  x$mass<-m; x
}
ra_capture <- function(expr) {
  w<-character(); z<-withCallingHandlers(expr,warning=function(e){w<<-c(w,conditionMessage(e));invokeRestart('muffleWarning')})
  list(value=z,warnings=w)
}

testthat::test_that('linear regional scaling avoids premature subnormal rounding', {
  smallest <- .Machine$double.xmin*.Machine$double.eps
  # All expectations below are integer multiples of the minimum subnormal.
  testthat::expect_identical(.rmst_linear_contribution(smallest,10,11,0,20),10*smallest)
  testthat::expect_identical(.rmst_linear_contribution(smallest,10,14,0,20),12*smallest)
  testthat::expect_identical(.rmst_linear_contribution(smallest,10,14,0,12),12*smallest)
  testthat::expect_identical(.rmst_linear_contribution(2*smallest,10,14,0,12),23*smallest)
  testthat::expect_identical(.rmst_linear_contribution(smallest,0,2,0,2),smallest)
  testthat::expect_identical(.rmst_linear_contribution(smallest,0,4,0,4),2*smallest)
  testthat::expect_identical(.rmst_linear_contribution(smallest,0,8,0,8),4*smallest)
  testthat::expect_true(is.na(.rmst_linear_contribution(smallest,0,1,0,1)))
  testthat::expect_true(is.na(.rmst_linear_contribution(smallest,0,1,0,.5)))
  for(shift in c(-100,0,100)) {
    testthat::expect_identical(.rmst_linear_contribution(smallest,10+shift,14+shift,shift,12+shift),12*smallest)
  }
  x<-ra_fit(c(10,30),c(11,30),c(smallest,1),c(FALSE,TRUE),c(TRUE,TRUE))
  before<-serialize(x,NULL)
  z<-ra_capture(rmst(x,c(0,5,10,10.5,11,20,40),'linear'))
  testthat::expect_length(z$warnings,0)
  testthat::expect_identical(z$value$value_status,rep('defined',7))
  testthat::expect_identical(z$value$rmst,c(0,5,10,10.5,11,20,30))
  testthat::expect_identical(attr(z$value,'diagnostics')$positive_regions,1:2)
  testthat::expect_identical(serialize(x,NULL),before)
})

testthat::test_that('linear scaling preserves narrow and enormous finite intervals', {
  tiny <- .Machine$double.xmin*.Machine$double.eps
  big <- .Machine$double.xmax
  testthat::expect_identical(.rmst_linear_contribution(1,0,big,0,big),big/2)
  testthat::expect_equal(.rmst_linear_contribution(.5,-big,big,-big,big),big/2,tolerance=1e-15)
  testthat::expect_true(is.na(.rmst_linear_contribution(1,0,big,-big,big)))
  testthat::expect_true(is.finite(.rmst_linear_contribution(.5,0,big,-big,big)))
  # A genuinely unrepresentable complete contribution must remain unresolved.
  testthat::expect_true(is.na(.rmst_linear_contribution(1,-1e308,1e-20,0,1e-20)))
  testthat::expect_equal(.rmst_linear_contribution(tiny,0,1e308,0,1e308),tiny*5e307,tolerance=1e-15)
  testthat::expect_identical(.rmst_linear_contribution(1,1,1+.Machine$double.eps,1,1+.Machine$double.eps),.Machine$double.eps/2)
  testthat::expect_identical(.rmst_linear_contribution(1,0,2*tiny,0,2*tiny),tiny)
  testthat::expect_equal(.rmst_linear_contribution(1,-1e308,1e-5,0,1e-5),5e-319,tolerance=1e-15)
})

testthat::test_that('bounds and step remain identical to the frozen pre-fix implementation', {
  old<-new.env(parent=environment(rmst.survic_turnbull))
  sys.source(testthat::test_path('fixtures','rmst-before-linear-fix.R'),old)
  set.seed(20261122)
  fits<-list(ra_fit(c(10,30),c(11,30),c(.Machine$double.xmin*.Machine$double.eps,1),c(FALSE,TRUE),c(TRUE,TRUE)),
    ra_fit(-1e308,1e308,1),turnbull(2,Inf))
  for(k in 1:15) {
    mass<-tabulate(sample(1:4,64,TRUE),nbins=4)/64
    fits[[length(fits)+1L]]<-ra_fit(c(1,3,6,9),c(2,4,7,10),mass)
  }
  for(x in fits) for(kind in c('bounds','step','linear')) {
    tau<-c(0,1.5,5,20,40)
    a<-ra_capture(rmst(x,tau,kind))
    b<-ra_capture(old$rmst.survic_turnbull(x,tau,kind))
    a$value <- as.data.frame(a$value)
    if(kind!='linear') testthat::expect_identical(a,b) else {
      for(nm in setdiff(names(a$value),c('rmst','value_status')))
        testthat::expect_identical(a$value[[nm]],b$value[[nm]])
      da<-attr(a$value,'diagnostics'); db<-attr(b$value,'diagnostics')
      testthat::expect_identical(da[setdiff(names(da),'numerical_issues')],db[setdiff(names(db),'numerical_issues')])
      testthat::expect_identical(da$numerical_issues[da$numerical_issues$field!='rmst',],
        db$numerical_issues[db$numerical_issues$field!='rmst',])
    }
  }
})
testthat::test_that('RMST dispatch, schema, ordering and zero windows are preserved', {
  x<-turnbull(c(1,4),c(1,4)); before<-serialize(x,NULL)
  for(kind in c('bounds','step','linear')) {
    z<-rmst(x,c(late=5,early=0,again=5,middle=2),kind)
    testthat::expect_identical(z$rmst,c(2.5,0,2.5,1.5))
    testthat::expect_true(all(z$identified & z$lower_attainable & z$upper_attainable))
    testthat::expect_identical(z$tau_index,1:4)
    testthat::expect_identical(attr(z,'tau_names'),c('late','early','again','middle'))
    testthat::expect_identical(class(z),c('survic_functional','data.frame'))
    testthat::expect_identical(nrow(rmst(x,numeric(),kind)),0L)
  }
  testthat::expect_identical(serialize(x,NULL),before)
  testthat::expect_error(rmst(list(),1),'marginal')
  if('SurvIC' %in% loadedNamespaces()) testthat::expect_identical(environment(utils::getS3method('rmst','survic_turnbull')),asNamespace('SurvIC'))
})
testthat::test_that('finite intervals have sharp bounds and exact uniform integrals', {
  for(lc in c(FALSE,TRUE)) for(rc in c(FALSE,TRUE)) {
    x<-ra_fit(2,4,1,lc,rc)
    b<-rmst(x,c(1,2,3,4,5))
    testthat::expect_identical(b$lower,c(1,2,2,2,2))
    testthat::expect_identical(b$upper,c(1,2,3,4,4))
    testthat::expect_identical(b$identified,c(TRUE,TRUE,FALSE,FALSE,FALSE))
    testthat::expect_identical(b$lower_attainable,c(TRUE,TRUE,lc,lc,lc))
    testthat::expect_identical(b$upper_attainable,c(TRUE,TRUE,TRUE,rc,rc))
    testthat::expect_identical(rmst(x,c(1,2,3,4,5),'linear')$rmst,c(1,2,2.75,3,3))
    s<-rmst(x,c(1,2,3,4,5),'step')
    testthat::expect_identical(s$rmst,if(rc)c(1,2,3,4,4) else c(1,2,NA_real_,NA_real_,NA_real_))
    testthat::expect_identical(s$lower,b$lower)
    testthat::expect_identical(s$upper,b$upper)
  }
})
testthat::test_that('unbounded regions and isolated undefined endpoints do not invent values', {
  x<-turnbull(2,Inf)
  for(kind in c('step','linear')) {
    z<-rmst(x,c(1,2,5),kind)
    testthat::expect_identical(z$rmst,c(1,2,NA_real_))
    testthat::expect_identical(z$lower,c(1,2,2))
    testthat::expect_identical(z$upper,c(1,2,5))
    testthat::expect_identical(z$upper_attainable,rep(TRUE,3))
  }
  x<-ra_fit(2,Inf,1,TRUE,FALSE)
  testthat::expect_true(is.na(surv_at(x,2,'linear')$survival))
  testthat::expect_identical(rmst(x,2,'linear')$rmst,2)
  x<-turnbull(NA_real_,2)
  z<-ra_capture(rmst(x,c(1,3),'bounds'))
  testthat::expect_identical(z$value$lower,c(0,0))
  testthat::expect_identical(z$value$upper,c(1,2))
  testthat::expect_true(all(z$value$lower_attainable & z$value$upper_attainable))
  testthat::expect_identical(ra_capture(rmst(x,3,'step'))$value$rmst,2)
  testthat::expect_true(is.na(ra_capture(rmst(x,3,'linear'))$value$rmst))
  testthat::expect_identical(ra_capture(rmst(x,4,'linear',start=3))$value$rmst,0)
})
testthat::test_that('origins and earlier support have explicit duration interpretations', {
  x<-turnbull(12,12,time_origin=10)
  testthat::expect_identical(rmst(x,c(10,11,15))$rmst,c(0,1,2))
  testthat::expect_identical(rmst(x,15,start=0)$rmst,12)
  testthat::expect_identical(attr(rmst(x,15),'interpretation'),'restricted_lifetime')
  z<-ra_capture(rmst(x,c(13,15),start=13))
  testthat::expect_identical(z$value$rmst,c(0,0))
  testthat::expect_identical(attr(z$value,'interpretation'),'window_area')
  testthat::expect_length(z$warnings,1)
  x<-ra_fit(-2,2,1)
  z<-ra_capture(rmst(x,1,'linear'))
  testthat::expect_identical(z$value$rmst,.375)
  testthat::expect_identical(z$value$lower,0)
  testthat::expect_identical(z$value$upper,1)
  testthat::expect_true(z$value$lower_attainable && z$value$upper_attainable)
  for(kind in c('bounds','step','linear')) {
    a<-rmst(ra_fit(2,4,1),c(1,3,5),kind)
    b<-rmst(ra_fit(12,14,1),c(11,13,15),kind,start=10)
    for(field in c('lower','upper','identified','lower_attainable','upper_attainable','rmst')) testthat::expect_identical(a[[field]],b[[field]])
  }
})
testthat::test_that('zero and tiny masses do not change geometric identification', {
  x<-ra_fit(c(-Inf,2),c(1,2),c(0,1),c(FALSE,TRUE),c(TRUE,TRUE))
  z<-ra_capture(rmst(x,3,'linear'))
  testthat::expect_length(z$warnings,0)
  testthat::expect_identical(z$value$rmst,2)
  tiny<-2^-54
  x<-ra_fit(c(0,2),c(1,2),c(tiny,1),c(FALSE,TRUE),c(TRUE,TRUE))
  z<-rmst(x,3,type="bounds")
  testthat::expect_false(z$identified)
  testthat::expect_identical(z$value_status,'set_valued')
  smallest<-.Machine$double.xmin*.Machine$double.eps
  x<-ra_fit(c(0,2),c(1,2),c(smallest,1),c(FALSE,TRUE),c(TRUE,TRUE))
  z<-ra_capture(rmst(x,.5,'step'))$value
  testthat::expect_identical(z$value_status,'numerical_unresolved')
  testthat::expect_true(is.finite(z$lower))
  testthat::expect_false(z$identified)
  testthat::expect_true(nrow(attr(z,'diagnostics')$numerical_issues)>0)
})
testthat::test_that('extreme coordinates use scaled products and preserve unaffected flags', {
  maximum <- .Machine$double.xmax
  exact <- turnbull(maximum,maximum)
  testthat::expect_identical(rmst(exact,maximum)$rmst,maximum)
  testthat::expect_identical(rmst(ra_fit(0,maximum,1),maximum,'linear')$rmst,maximum/2)
  x<-ra_fit(c(-1e308,1e308),c(-1e308,1e308),c(.5,.5),rep(TRUE,2),rep(TRUE,2))
  z<-rmst(x,1e308,start=-1e308)
  testthat::expect_equal(z$rmst/1e308,1)
  x<-ra_fit(-1e308,1e308,1)
  z<-ra_capture(rmst(x,1e308,'linear',start=-1e308))$value
  testthat::expect_equal(z$rmst/1e308,1)
  testthat::expect_identical(z$lower,0)
  testthat::expect_true(is.na(z$upper))
  testthat::expect_identical(z$value_status,'defined')
  testthat::expect_false(z$identified)
  x<-ra_fit(1,1+.Machine$double.eps,1)
  testthat::expect_identical(rmst(x,1+.Machine$double.eps,'linear',start=1)$rmst,.Machine$double.eps/2)
})
testthat::test_that('nonconvergence and invalid arguments retain the established contracts', {
  x<-turnbull(1,1)
  for(t in list(NA_real_,Inf,-Inf,TRUE,'1',matrix(1),as.Date('2000-01-01')))
    testthat::expect_error(rmst(x,t),'tau')
  for(s in list(NA_real_,Inf,numeric(),c(0,1),matrix(0),TRUE)) testthat::expect_error(rmst(x,2,start=s),'start')
  testthat::expect_error(rmst(x,-1),'after')
  testthat::expect_error(rmst(x,2,foo=stop('not evaluated')),'Unknown RMST')
  y<-x;y$mass<- -1;testthat::expect_error(rmst(y,2),'mass')
  x<-suppressWarnings(turnbull(c(1,0,1,3),c(1,2,3,3),maxit=1,tol=1e-12))
  z<-ra_capture(rmst(x,numeric(),start=10))
  testthat::expect_length(z$warnings,1)
  testthat::expect_match(z$warnings,'convergence')
  testthat::expect_identical(nrow(z$value),0L)
})
testthat::test_that('independent piecewise integration agrees with survival evaluation', {
  set.seed(20261121)
  for(k in 1:30) {
    m<-sample(2:8,1); counts<-tabulate(sample(seq_len(m),64,TRUE),nbins=m)
    l<-3*seq_len(m); r<-l+2
    x<-ra_fit(l,r,counts/64)
    for(kind in c('bounds','step','linear')) {
      tau<-c(1,4,7,3*m+3)
      z<-rmst(x,tau,kind)
      for(i in seq_along(tau)) {
        cuts<-sort(unique(c(0,tau[i],l[l>0 & l<tau[i]],r[r>0 & r<tau[i]])))
        mid<-head(cuts,-1)+diff(cuts)/2
        s<-surv_at(x,mid,kind)
        if(kind=='bounds') {
          testthat::expect_equal(z$lower[i],sum(diff(cuts)*s$lower),tolerance=1e-13)
          testthat::expect_equal(z$upper[i],sum(diff(cuts)*s$upper),tolerance=1e-13)
        } else testthat::expect_equal(z$rmst[i],sum(diff(cuts)*s$survival),tolerance=1e-13)
      }
      testthat::expect_true(all(diff(z$lower)>=0 & diff(z$upper)>=0))
    }
  }
})
