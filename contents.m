% Low-Field NMR Toolbox.
% Version 3.0.1 11-Jul-2004
%
% References:
%  Pedersen,H.T.; Bro,R. and Engelsen,S.B.:
%   "Towards Rapid and Unique Curve Resolution of Low-Field NMR Relaxation Data.
%    Tri-linear SLICING versus Two-dimensional Curve Fitting", 
%    Journal of Magnetic Resonance (2002), 157, 141-155.
% 
%  Engelsen, S.B. and Bro, R.:
%   "PowerSlicing", Journal of Magnetic Resonance (2003).
%
%  Søren Balling Engelsen & Henrik Toft Pedersen & Rasmus Bro 2001-2003
%  The Royal Veterinary and Agricultural University
%  Food Technology, Rolighedsvej 30
%  DK-1954 Frederiksberg C
%  Fax: +45 35 28 32 45
%
% SLICING:
% SLICING       Calculates a solution to the SLICING problem using the 
%               Power-SLICING scheme. Uses: TXFUN and EXPRELAX.
%
% Exponential fitting:
% EXPRELAX      Main program for fitting. Use: TXFUN.
% EXPFIT        Loop for performing multiple sample fitting. Output time 
%               constants are sorted in ascending  order and the amplitudes
%               subsequently accordingly. Uses: EXPRELAX and TXFUN.
% JACKKNIFE     Cross validation routine for exponential fitting. Use: JKVAL.
% JKVAL         Function for validation used by JACKKNIFE
%
% TXFUN         File containing all minimisation functions for the different
%               options given in EXPRELAX.
%
% Phase rotation:
% PCC           Principal Phase Correction for quadrature FID or CPMG data.
%
%
% Version 3.0.1 : Corrected a minor problem in lagging