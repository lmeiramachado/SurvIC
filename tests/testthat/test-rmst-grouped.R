rg_fixture <- function() {
  d <- data.frame(L=c(0,3,5,10,15,20,8), R=c(1,4,5,12,18,Inf,8),
    g=factor(c(rep('A',3),rep('B',3),'zero'),levels=c('B','unused','A','zero')),
    w=c(1,1,2,1,1,2,0))
  suppressWarnings(turnbull_by(survival::Surv(L,R,type='interval2')~g,d,weights=w))
}
rg_capture <- function(expr) {
  warnings <- list()
  result <- withCallingHandlers(expr,warning=function(w) {
    warnings[[length(warnings)+1L]] <<- w; invokeRestart('muffleWarning')
  })
  list(result=result,warnings=warnings)
}
rg_snapshot <- function(x) serialize(x,NULL,refhook=function(z) if(is.environment(z)) 'environment' else NULL)

testthat::test_that('grouped linear RMST inherits the subnormal regional fix', {
  testthat::skip_if_not_installed('survival')
  d<-data.frame(L=rep(c(10,30),2),R=rep(c(11,30),2),g=rep(c('A','B'),each=2))
  x<-turnbull_by(survival::Surv(L,R,type='interval2')~g,d)
  for(g in 1:2) x$fits[[g]]$mass<-c(.Machine$double.xmin*.Machine$double.eps,1)
  before<-rg_snapshot(x)
  cap<-rg_capture(rmst(x,c(20,40),'linear'))
  testthat::expect_length(cap$warnings,0)
  testthat::expect_identical(cap$result$rmst,c(20,30,20,30))
  testthat::expect_identical(cap$result$value_status,rep('defined',4))
  for(g in 1:2) {
    expected<-rmst(x$fits[[g]],c(20,40),'linear')
    testthat::expect_identical(attr(cap$result,'diagnostics')[[g]],attr(expected,'diagnostics'))
    testthat::expect_identical(x$fits[[g]]$mass[1],.Machine$double.xmin*.Machine$double.eps)
  }
  testthat::expect_identical(rg_snapshot(x),before)
})
rg_compare <- function(x,tau,kind,start=NULL) {
  z <- rg_capture(rmst(x,tau,kind,start))$result
  for(g in seq_along(x$fits)) {
    if(is.null(x$fits[[g]])) next
    expected <- rg_capture(rmst(x$fits[[g]],tau,kind,start))$result
    rows <- which(z$group_id==x$groups$group_id[g])
    for(column in names(expected)) testthat::expect_identical(z[[column]][rows],expected[[column]])
    testthat::expect_identical(attr(z,'diagnostics')[[g]],attr(expected,'diagnostics'))
    a <- attributes(expected)
    testthat::expect_identical(attr(z,'marginal_metadata')[[g]],a[!names(a)%in%c('names','row.names','class','diagnostics','survic_converged')])
  }
  z
}

testthat::test_that('grouped RMST delegates all values and attributes without reordering', {
  testthat::skip_if_not_installed('survival')
  x<-rg_fixture(); before<-rg_snapshot(x)
  for(kind in c('bounds','step','linear')) {
    tau<-c(late=25,early=0,repeat_late=25,middle=8)
    z<-rg_compare(x,tau,kind)
    testthat::expect_identical(class(z),c('survic_functional','data.frame'))
    testthat::expect_identical(z$group_id,rep(x$groups$group_id,each=4))
    testthat::expect_identical(z$tau_index,rep(1:4,3))
    testthat::expect_identical(attr(z,'groups'),x$groups)
    testthat::expect_identical(attr(z,'group_levels'),x$group_levels)
    testthat::expect_identical(attr(z,'tau_names'),names(tau))
    testthat::expect_identical(attr(z,'type'),kind)
    testthat::expect_identical(names(attr(z,'diagnostics')),x$groups$group_id)
    empty<-rg_compare(x,numeric(),kind)
    testthat::expect_identical(nrow(empty),0L)
    testthat::expect_identical(names(empty),names(z))
    testthat::expect_identical(empty$lower,numeric())
    testthat::expect_identical(empty$tau_index,integer())
    testthat::expect_identical(attr(empty,'effective_start'),c(g1=0,g2=0,g3=NA_real_))
  }
  testthat::expect_identical(rg_snapshot(x),before)
  testthat::expect_identical(rmst(x,1),rmst(x,1,type='step'))
  if('SurvIC'%in%loadedNamespaces()) {
    testthat::expect_identical(environment(utils::getS3method('rmst','survic_turnbull_grouped')),asNamespace('SurvIC'))
    testthat::expect_true(length(utils::help('rmst.survic_turnbull_grouped',package='SurvIC'))>0)
  }
})

testthat::test_that('unavailable fits never fabricate zero areas or starts', {
  testthat::skip_if_not_installed('survival')
  x<-rg_fixture()
  for(kind in c('bounds','step','linear')) for(start in list(NULL,0,2)) {
    cap<-rg_capture(rmst(x,c(2,25),kind,start)); z<-cap$result
    rows<-z$group_id=='g3'
    testthat::expect_true(all(is.na(z[rows,c('start','lower','upper','lower_attainable','upper_attainable','identified','rmst','converged')])))
    testthat::expect_identical(z$value_status[rows],rep('unavailable_fit',2))
    testthat::expect_identical(z$status[rows],rep('no_positive_weight',2))
    testthat::expect_null(attr(z,'diagnostics')$g3)
    testthat::expect_null(attr(z,'marginal_metadata')$g3)
  }
  z<-rmst(x,25,'linear')
  testthat::expect_identical(z$value_status,c('undefined_representation','defined','unavailable_fit'))
})

testthat::test_that('different actual origins resolve independently without repairing objects', {
  testthat::skip_if_not_installed('survival')
  d<-data.frame(L=c(2,4,12,14),R=c(2,4,12,14),g=c('A','A','B','B'))
  x<-turnbull_by(survival::Surv(L,R,type='interval2')~g,d)
  # Replace fits by independently estimated marginals with matching rows/IDs.
  x$fits[[1]]<-turnbull(c(2,4),c(2,4),ids=1:2,time_origin=1)
  x$fits[[2]]<-turnbull(c(12,14),c(12,14),ids=3:4,time_origin=10)
  before<-rg_snapshot(x)
  for(kind in c('bounds','step','linear')) {
    z<-rg_compare(x,c(10,15,10),kind)
    testthat::expect_identical(z$start,c(rep(1,3),rep(10,3)))
    testthat::expect_identical(attr(z,'effective_start'),c(g1=1,g2=10))
    testthat::expect_identical(attr(z,'marginal_metadata')$g2$time_origin,10)
    testthat::expect_identical(z$rmst,c(2,2,2,0,3,0))
    rg_compare(x,numeric(),kind)
    explicit<-rg_compare(x,c(10,15),kind,0)
    testthat::expect_true(all(explicit$start==0))
  }
  testthat::expect_error(rmst(x,9),'Group g2.*after')
  testthat::expect_identical(rg_snapshot(x),before)
  y<-x; attr(y$fits[[2]]$data,'time_origin')<-NULL
  testthat::expect_error(rmst(y,15),'origin')
  y<-x; y$fits[[2]]$time_origin<-20
  testthat::expect_error(rmst(y,25),'time_origin')
})

testthat::test_that('window area and nonconvergence warnings aggregate once', {
  testthat::skip_if_not_installed('survival')
  d<-data.frame(L=rep(c(1,0,1,3),2),R=rep(c(1,2,3,3),2),g=rep(c('A','B'),each=4))
  x<-suppressWarnings(turnbull_by(survival::Surv(L,R,type='interval2')~g,d,maxit=1,tol=1e-12))
  for(tau in list(c(2,5,2),numeric())) for(kind in c('bounds','step','linear')) {
    cap<-rg_capture(rmst(x,tau,kind,start=2))
    testthat::expect_length(cap$warnings,1)
    testthat::expect_match(conditionMessage(cap$warnings[[1]]),'Group g1:.*window_area')
    testthat::expect_match(conditionMessage(cap$warnings[[1]]),'Group g2:')
    testthat::expect_match(conditionMessage(cap$warnings[[1]]),'convergence')
    testthat::expect_identical(attr(cap$result,'marginal_metadata')$g1$interpretation,'window_area')
    rg_compare(x,tau,kind,2)
  }
})

testthat::test_that('open and unbounded supports, zero and tiny masses keep marginal diagnostics', {
  testthat::skip_if_not_installed('survival')
  d<-data.frame(L=rep(1:3,2),R=rep(1:3,2),g=rep(c('A','B'),each=3))
  x<-turnbull_by(survival::Surv(L,R,type='interval2')~g,d)
  x$fits[[1]]$regions<-data.frame(region=1:3,left=c(0,2,4),right=c(1,3,4),
    left_closed=c(FALSE,FALSE,TRUE),right_closed=c(FALSE,TRUE,TRUE),point=c(FALSE,FALSE,TRUE),unbounded=rep(FALSE,3))
  x$fits[[1]]$mass<-c(.Machine$double.xmin*.Machine$double.eps,0,1)
  x$fits[[2]]$regions<-data.frame(region=1:3,left=c(-Inf,2,4),right=c(1,3,Inf),
    left_closed=rep(FALSE,3),right_closed=c(TRUE,TRUE,FALSE),point=rep(FALSE,3),unbounded=c(TRUE,FALSE,TRUE))
  x$fits[[2]]$mass<-c(.5,0,.5)
  before<-rg_snapshot(x)
  for(kind in c('bounds','step','linear')) {
    cap<-rg_capture(rmst(x,c(.5,0,5),kind)); z<-rg_compare(x,c(.5,0,5),kind)
    testthat::expect_length(cap$warnings,1)
    testthat::expect_match(conditionMessage(cap$warnings[[1]]),'Numerically unresolved')
    testthat::expect_true(nrow(attr(z,'diagnostics')$g1$numerical_issues)>0)
    testthat::expect_identical(attr(z,'diagnostics')$g2$zero_mass_regions,2L)
    testthat::expect_identical(attr(z,'marginal_metadata')$g2$interpretation,'window_area')
    testthat::expect_true(is.finite(z$lower[1]))
  }
  testthat::expect_identical(rg_snapshot(x),before)
})

testthat::test_that('all finite endpoint conventions and category metadata remain unchanged', {
  testthat::skip_if_not_installed('survival')
  f<-factor(c('a:b','a:b','a','a'),levels=c('a','a:b','unused'))
  class(f)<-c('special_factor',class(f))
  d<-data.frame(L=c(2,2,12,12),R=c(4,4,14,14),g=f,h=c('c','c','b:c','b:c'),
    w=c(1e-300,1e-300,1e300,1e300))
  x<-turnbull_by(survival::Surv(L,R,type='interval2')~g+h,d,weights=w,time_origin=0)
  for(lc in c(FALSE,TRUE)) for(rc in c(FALSE,TRUE)) {
    y<-x
    y$fits[[1]]$regions$left_closed[]<-lc
    y$fits[[1]]$regions$right_closed[]<-rc
    for(kind in c('bounds','step','linear')) {
      z<-rg_compare(y,c(0,13,20,13),kind)
      testthat::expect_identical(attr(z,'group_levels'),x$group_levels)
      testthat::expect_identical(attr(z,'groups')$categories,x$groups$categories)
      testthat::expect_identical(attr(z,'time_origin'),0)
      testthat::expect_identical(z$lower_attainable[2],lc)
      testthat::expect_true(z$upper_attainable[2])
    }
  }
  single<-turnbull_by(survival::Surv(L,R,type='interval2')~g,d[d$g=='a',],weights=w)
  for(kind in c('bounds','step','linear')) rg_compare(single,c(0,13,20),kind)
})

testthat::test_that('invalid arguments and malformed objects stop with informative errors', {
  testthat::skip_if_not_installed('survival')
  x<-rg_fixture()
  for(tau in list(NA_real_,Inf,NaN,TRUE,'1',matrix(1),as.Date('2000-01-01')))
    testthat::expect_error(rmst(x,tau),'tau')
  for(start in list(NA_real_,Inf,numeric(),c(0,1),TRUE,matrix(0)))
    testthat::expect_error(rmst(x,2,start=start),'start')
  testthat::expect_error(rmst(x,1,foo=stop('not evaluated')),'Unknown RMST')
  testthat::expect_error(rmst(x,1,type='other'))
  for(field in c('groups','fits','rows','control','diagnostics','time_origin')) {
    y<-x; y[[field]]<-NULL
    testthat::expect_error(rmst(y,2),'Invalid grouped')
  }
  y<-x; y$time_origin<-NA_real_; testthat::expect_error(rmst(y,2),'time_origin')
  y<-x; y$fits[[1]]$mass[1]<- -1; testthat::expect_error(rmst(y,2),'mass')
  y<-x; y$fits[3]<-list(x$fits[[1]]); testthat::expect_error(rmst(y,2),'unavailable marginal')
})

testthat::test_that('delegation is once per available group and preserves unexpected conditions', {
  testthat::skip_if_not_installed('survival')
  x<-rg_fixture(); original<-environment(rmst.survic_turnbull_grouped)
  isolated<-new.env(parent=original); f<-rmst.survic_turnbull_grouped; environment(f)<-isolated
  calls<-0L
  isolated$rmst.survic_turnbull<-function(...) {calls<<-calls+1L; get('rmst.survic_turnbull',original)(...)}
  for(nm in c('turnbull','turnbull_by','.ic_validate','.ic_support','.ic_incidence','.turnbull_em'))
    assign(nm,function(...) stop('Forbidden estimation call'),isolated)
  testthat::expect_identical(f(x,2),rmst(x,2)); testthat::expect_identical(calls,2L)
  calls<-0L; f(x,numeric()); testthat::expect_identical(calls,2L)
  isolated$rmst.survic_turnbull<-function(...) {
    warning(structure(list(message='extra warning',call=NULL,token=42L),class=c('extra_warning','warning','condition')))
    get('rmst.survic_turnbull',original)(...)
  }
  cap<-rg_capture(f(x,2)); testthat::expect_length(cap$warnings,2)
  testthat::expect_s3_class(cap$warnings[[1]],'extra_warning')
  testthat::expect_identical(cap$warnings[[1]]$token,42L)
  testthat::expect_identical(cap$warnings[[1]]$group_id,'g1')
  isolated$rmst.survic_turnbull<-function(...) stop('numeric failure')
  testthat::expect_error(f(x,2),'Group g1: numeric failure')
  isolated$rmst.survic_turnbull<-function(...) data.frame(tau=2)
  testthat::expect_error(f(x,2),'Group g1: invalid marginal')
  testthat::expect_false(.rmst_group_known_warning('Numerically unresolved RMST components; see diagnostics$numerical_issues. Extra information'))
})
