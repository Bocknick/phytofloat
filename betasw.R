#Pure-seawater volume scattering function, after Zhang, Hu & He (2009),
#"Scattering by pure seawater: Effect of salinity", Optics Express 17(7):5698-5710.
#
#Written to recover the missing fpFiles/Data/Boussole/contribution_sw.txt used by
#getBioData() in importScripts.R -- see verify_contrib_sw.R for the derivation and
#the notes at importScripts.R:335 for how the recovered scalar is applied.
#
#Nothing in the pipeline sources this file at run time; the PERLE correction uses a
#hard-coded scalar so the reproduction stays bit-exact. Source it when you want a
#per-bottle seawater correction, or to re-check the scalar.
#
#All functions are vectorised over Tc and S.

#Refractive index of seawater, and its derivative w.r.t. salinity (Quan & Fry 1995)
RInw <- function(lambda, Tc, S){
  n0 <- 1.31405; n1 <- 1.779e-4; n2 <- -1.05e-6; n3 <- 1.6e-8; n4 <- -2.02e-6
  n5 <- 15.868; n6 <- 0.01155; n7 <- -0.00423; n8 <- -4382; n9 <- 1.1455e6
  nsw <- n0 + (n1 + n2*Tc + n3*Tc^2)*S + n4*Tc^2 +
    (n5 + n6*S + n7*Tc)/lambda + n8/lambda^2 + n9/lambda^3
  dnswds <- n1 + n2*Tc + n3*Tc^2 + n6/lambda
  list(nsw = nsw, dnswds = dnswds)
}

#Isothermal compressibility of seawater, in Pa^-1 (Lepple & Millero 1971 / Millero 1980)
BetaT <- function(Tc, S){
  #pure water secant bulk modulus
  kw <- 19652.21 + 148.4206*Tc - 2.327105*Tc^2 + 1.360477e-2*Tc^3 - 5.155288e-5*Tc^4
  a0 <- 54.6746 - 0.603459*Tc + 1.09987e-2*Tc^2 - 6.167e-5*Tc^3
  b0 <- 7.944e-2 + 1.6483e-2*Tc - 5.3009e-4*Tc^2
  Ks <- kw + a0*S + b0*S^1.5
  1/Ks*1e-5
}

#Density of seawater at the surface, in kg m^-3 (UNESCO 1983)
rhou_sw <- function(Tc, S){
  a0 <- 8.24493e-1; a1 <- -4.0899e-3; a2 <- 7.6438e-5; a3 <- -8.2467e-7; a4 <- 5.3875e-9
  a5 <- -5.72466e-3; a6 <- 1.0227e-4; a7 <- -1.6546e-6; a8 <- 4.8314e-4
  b0 <- 999.842594; b1 <- 6.793952e-2; b2 <- -9.09529e-3
  b3 <- 1.001685e-4; b4 <- -1.120083e-6; b5 <- 6.536332e-9
  density_w <- b0 + b1*Tc + b2*Tc^2 + b3*Tc^3 + b4*Tc^4 + b5*Tc^5
  density_w + ((a0 + a1*Tc + a2*Tc^2 + a3*Tc^3 + a4*Tc^4)*S +
                 (a5 + a6*Tc + a7*Tc^2)*S^1.5 + a8*S^2)
}

#Salinity derivative of the natural log of water activity (Millero & Leung 1976)
dlnasw_ds <- function(Tc, S){
  -(5.58651e-4 + 2.40452e-7*Tc - 3.12165e-9*Tc^2 + 2.40808e-11*Tc^3) +
    1.5*(1.79613e-5 - 9.9422e-8*Tc + 2.08919e-9*Tc^2 - 1.39872e-11*Tc^3)*S^0.5 +
    2*(-2.31065e-6 - 1.37674e-9*Tc - 1.93316e-11*Tc^2)*S
}

#Density derivative of the refractive index, Proutiere-Megnassan-Hucteau form
PMH <- function(n_wat){
  n_wat2 <- n_wat^2
  (n_wat2 - 1)*(1 + 2/3*(n_wat2 + 2)*(n_wat/3 - 1/3/n_wat)^2)
}

#Volume scattering function of pure seawater.
#  lambda : wavelength, nm
#  Tc     : temperature, degrees C
#  S      : salinity, PSU
#  theta  : scattering angle, degrees
#  delta  : depolarisation ratio (0.039 per Farinato & Rowell 1976, the ZHH2009 default)
#Returns betasw   : beta_sw(theta), m^-1 sr^-1
#        beta90sw : beta_sw(90 deg), m^-1 sr^-1
#        bsw      : total scattering coefficient, m^-1
#        bbsw     : backscattering coefficient (= bsw/2, the VSF is symmetric), m^-1
betasw_ZHH2009 <- function(lambda, Tc, S, theta, delta = 0.039){
  Na <- 6.0221417930e23   #Avogadro
  Kbz <- 1.3806503e-23    #Boltzmann
  M0 <- 18e-3             #molecular weight of water, kg mol^-1
  Tk <- Tc + 273.15
  rad <- theta*pi/180

  ri <- RInw(lambda, Tc, S)
  nsw <- ri$nsw
  dnds <- ri$dnswds

  #density fluctuation term
  beta_df <- pi*pi/2*((lambda*1e-9)^(-4))*Kbz*Tk*BetaT(Tc, S)*PMH(nsw)^2*
    (6 + 6*delta)/(6 - 7*delta)
  #concentration (salinity) fluctuation term
  flu_con <- S*M0*dnds^2/rhou_sw(Tc, S)/(-dlnasw_ds(Tc, S))/Na
  beta_cf <- 2*pi*pi*((lambda*1e-9)^(-4))*nsw^2*flu_con*(6 + 6*delta)/(6 - 7*delta)

  beta90sw <- beta_df + beta_cf
  bsw <- 8*pi/3*beta90sw*(2 + delta)/(1 + delta)
  betasw <- beta90sw*(1 + cos(rad)^2*(1 - delta)/(1 + delta))

  list(betasw = betasw, beta90sw = beta90sw, bsw = bsw, bbsw = bsw/2)
}

#Seawater contribution to the raw volume scattering measured by a WET Labs ECO-BB3,
#i.e. the quantity to subtract from (counts - dark)*slope before applying 2*pi*chi.
#Defaults are the BB3 700 nm channel and its 124 deg centroid angle.
bbp_sw_contribution <- function(Tc, S, lambda = 700, theta = 124){
  betasw_ZHH2009(lambda = lambda, Tc = Tc, S = S, theta = theta)$betasw
}

#Convert a measured beta at theta to particulate backscattering, the same algebra
#getBioData() applies to PERLE. chi = 1.076 is Sullivan et al. (2013) for 124 deg.
bbp_from_beta <- function(beta, Tc, S, lambda = 700, theta = 124, chi = 1.076){
  (beta - bbp_sw_contribution(Tc = Tc, S = S, lambda = lambda, theta = theta))*2*pi*chi
}

#The scalar hard-coded at importScripts.R:337. Recovered by algebraic inversion of the
#committed phytofloatData.csv; reproduced here to 5e-6 relative by ZHH2009 at BOUSSOLE
#deep-water T/S. See verify_contrib_sw.R.
CONTRIB_SW_PERLE <- 2.5193696146e-05

#Quick check that this file still reproduces the recovered scalar.
betasw_selftest <- function(tol = 1e-4){
  #BOUSSOLE deep Ligurian water; the original constant was a mean over such a profile
  modelled <- bbp_sw_contribution(Tc = 12.5, S = 38.4)/2
  relerr <- abs(modelled - CONTRIB_SW_PERLE)/CONTRIB_SW_PERLE
  cat(sprintf("ZHH2009 beta_sw(700nm,124deg,12.5C,38.4)/2 = %.10e\n", modelled))
  cat(sprintf("recovered contrib_sw                       = %.10e\n", CONTRIB_SW_PERLE))
  cat(sprintf("relative difference                        = %.2e (tol %.0e)\n", relerr, tol))
  if(relerr > tol) stop("betasw_ZHH2009() no longer reproduces the recovered contrib_sw")
  cat("PASS\n")
  invisible(relerr)
}
