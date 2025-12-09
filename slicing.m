function Model=Slicing(data,time,Fac,Slab,Lag);
%
% Slicing version 3.0
% SLICING: Calculates a single solution to the slicing problem 
%          using the specified number of factors. New version 
%          uses Power-Slicing
%
% The problem solved is: data = Scores*Loadings' + E 
% where 'Loadings' is a matrix of mono-exponential profiles
%
% References:
%  Pedersen,H.T.; Bro,R. and Engelsen,S.B.:
%   "Towards Rapid and Unique Curve Resolution of Low-Field NMR Relaxation Data.
%    Tri-linear SLICING versus Two-dimensional Curve Fitting", 
%    Journal of Magnetic Resonance (2002), 157, 141-155.
% 
%  Engelsen, S.B. and Bro, R.:
%   "PowerSlicing", Journal of Magnetic Resonance (2003), 163(1), 192-197.
%
%------------------- INPUT -------------------
%  data           Exponential decay profiles (objects) arranged in rows
%  time           Acquisition time axis (time axis for exponential decay)
%  Fac            Number of factors to use in the slicing model
%
%  Optional inputs Slab (>1) and Lag can be used for advanced settings.
%  Type slicing('IO') for help on this. Lag is the lag between consecutive 
%  slabs, but in PowerSlicing, index of the slab is used instead of lag.
%
%------------------- OUTPUT -------------------
%  Model.Scores   Scores calculated by slicing corresponding to the 
%                 pure exponential loadings
%  Model.Loadings Mono-exponential loadings calculated by slicing.
%  Model.T2       Time constants 
%  Model.detail   Additional outputs for advanced use
%
%  I/O:     
%  Model = Slicing(data,time,Fac);
%
%  Søren Balling Engelsen & Henrik Toft Pedersen & Rasmus Bro 2001-2004
%  The Royal Veterinary and Agricultural University
%  Food Technology, Rolighedsvej 30
%  DK-1954 Frederiksberg C
%  Fax: +45 35 28 32 45

warning off MATLAB:nearlySingularMatrix

if nargin==1 & ischar(data)
  disp(' ')
  disp(' Different possible I/O settings')
  disp(' DECRA:          Model = Slicing(data,time,Fac,2,1);')
  disp(' MultiSlicing:   Model = Slicing(data,time,Fac,4,[1 2 10 100]);')
  disp(' PowerSlicing:   Model = Slicing(data,time,Fac);  -  <default>')
  disp(' ')
  return
end
    
global no_print

% No slab and lag information => Powerslicing 
if nargin < 4
  [row,column] = size(data);
  MaxLag = floor(log(column)/log(2) - 1);
  Lag    = [2.^[0:MaxLag]];
  Slab   = length(Lag);
  fprintf('Power');
end
fprintf('Slicing with %i slabs using lag =',Slab); fprintf(' %i',Lag);
fprintf('\n');    % Include this so that error occuring will be written on a new line.


% First we check for some possible input errors

% too few input arguments
if nargin < 3
  error(['Wrong number of input arguments!',char(13),char(13),...
         'I/O: Model = slicing(data,time,Fac,Slab,Lag);'])
end

% equidistant time points
if any(abs(diff(time,2)) > eps*1e6)
  error('SLICING requires the time axis points to be equidistant!')
end

% Slab should be a scalar different from 1
if (length(Slab) > 1)
  error(['Slab must be a scalar! This is the number of slabs'])
elseif (Slab == 1)
  error(['Slab must be >= 2'])
end

% Lag can be either a scalar in which case equidistant regular slicing will be performed or 
% it can be a vector with specified lags for each slab
if (length(Lag) > 1) & (length(Lag) ~= Slab) 
  error(['If a vector of lag rather than a single value is specified the ',char(13)...
         'number of elements in the vector must be equal to number of Slab!'])
end

% ???
if size(time,1)<size(time,2)
  time=time';
end

% sometimes we use the first row in the data matrix as the time axis
if all(abs(diff(data(1,:),2)) < eps*1000) | (time == data(1,:)')
  disp(['WARNING: The first row of the data matrix appears to hold the time axis!',char(13)...
        '         The line is removed from the matrix so that data=data(2:end,:).'])
  data = data(2:end,:);
end
[row,column] = size(data);

% it is not possible to lag more than half of the timepoints
if Lag > floor(column/2)
	error(['Lag must be <= ',num2str(floor(column/2)),'!']);
end

%LET's ROLL
if length(Lag)==1
  X=data(:,1:end-(Slab-1)*Lag);
  for n = 2:Slab
    X = [X,data(:,1+Lag*(n-1):end-(Slab-n)*Lag)];
  end
elseif length(Lag)>1
  nvar = column - max(Lag);
  X=data(:,Lag(1):Lag(1)+nvar);
  for n = 2:Slab
    X = [X,data(:,Lag(n):Lag(n)+nvar)];
  end
end

Q			= size(X,2)/Slab;
DimX		= [row,Q,Slab];
[A,B,C]	    = dtld(X,DimX,Fac);
P           = B*diag(sign(sum(B)));   % Make sure that all loadings are decaying
Pexp	    = zeros(column,Fac);
T2data      = zeros(Fac,4);

for i = 1:Fac							% Create exponential loadings
  [conc,Tx,resi,offset] = exprelax(4,[time(1:Q),P(:,i)],1,0);
  component = exp(-time/Tx);
  Pexp(:,i)	= component/norm(component);              % Storing normalised loadings for later use
  e = conc*component(1:Q) - P(:,i);                   % Difference between exponential fit and DTLD
  resi = (1-(e'*e)/(P(:,i)'*P(:,i)))*100;             % Residual in percent
  T2data(i,:)	= [resi,NaN,conc,Tx];
end

Pexp = [Pexp,ones(column,1)];
try,   Aexp = data*pinv(Pexp');	       % New scores calculated to give optimal fit with pure exponential 
catch, Aexp = randn(row,Fac);, end     % loadings. If too many components are used "pinv" may fail.
SSE  = norm(data-Aexp*Pexp','fro');
Aexp = Aexp(:,1:Fac);
Pexp = Pexp(:,1:Fac);
[T2data,I] = sortrows(T2data,4);
      

Model.Scores    = Aexp(:,I);
Model.Loadings  = Pexp(:,I);
Model.T2        = T2data(:,4);
Model.description = ...
  ['Data approximation is Scores*Loadings'', where       ';...
   'Loadings are exponential decays given by T2 values. '];
Model.detail.description=...
['SSE      Residual squared sum of error (SSE) of the model calculated';...
'         as: SSE = norm(data - Scores*Loadings'',''fro'');             ';...
'MSE      Mean square error (SSE corrected for degrees of freedom):  ';...
'         MSE = SSE/(I*J - Fac*(I+J)); where [I,J] = size(data);     ';...
'Slab     The number of slabs used in the current model.             ';...
'Lag      The number of variables lagged in the current model.       ';...
'T1       The original scores returned from DTLD before              ';...
'         modification by the slicing algorithm.                     ';...
'         Included for diagnostic purposes.                          ';...
'P1       The original time mode loadings returned from DTLD         ';...
'         corrected to full length, but maintaining sign.            ';...
'         Included for diagnostic purposes.                          ';...
'P2       The original slab mode loadings returned from DTLD.        ';...
'         Included for diagnostic purposes.                          '];

Model.detail.Slab = Slab;
Model.detail.Lag       = Lag;
Model.detail.SSE       = SSE;
Model.detail.MSE       = SSE/(row*column - Fac*(row + column));
Model.detail.Quality.description = 'Similarity of exponential loadings and DTLD loadings in %';
Model.detail.Quality.value = T2data(:,1);
Model.detail.T1        = A(:,I);
Model.detail.P1        = P(:,I);
Model.detail.P2        = C(:,I);

% At this point most users would like to get the T2 values and their concentrations
% but obviously we need litle more work here
fprintf('\nCharacteristic relaxation times:\n');
fprintf(' %10.4f',Model.T2);
fprintf('\n');
fprintf('Model error: %10.5f\n', Model.detail.SSE);
fprintf('\n');

%************************************************************************************************************
%************************************************************************************************************
%************************************************************************************************************
function [A,B,C,fit]=dtld(X,DimX,F,SmallMode);


% $ Version 1.02 $ Date 28. July 1998 $ Not compiled $
% $ Version 1.03 $ Date 25. April 1999 $ Not compiled $
%
% See also:
% 'gram' 
%
% Copyright, 1998 - 
% This M-file and the code in it belongs to the holder of the
% copyrights and is made public under the following constraints:
% It must not be changed or modified and code cannot be added.
% The file must be regarded as read-only. Furthermore, the
% code can not be made part of anything but the 'N-way Toolbox'.
% In case of doubt, contact the holder of the copyrights.
%
% Rasmus Bro
% Chemometrics Group, Food Technology
% Department of Food and Dairy Science
% Royal Veterinary and Agricultutal University
% Rolighedsvej 30, DK-1958 Frederiksberg, Denmark
% Phone  +45 35283296
% Fax    +45 35283245
% E-mail rb@kvl.dk
%
%
% DIRECT TRILINEAR DECOMPOSITION
%
% calculate the parameters of the three-
% way PARAFAC model directly. The model
% is not the least-squares but will be close
% to for precise data with little model-error
%
% This implementation works with an optimal
% compression using least-squares Tucker3 fitting
% to generate two pseudo-observation matrices that
% maximally span the variation of all samples. per
% default the mode of smallest dimension is compressed
% to two samples, while the remaining modes are 
% compressed to dimension F.
% 
% For large arrays it is fastest to have the smallest
% dimension in the first mode
%
% INPUT
% [A,B,C]=dtld(X,DimX,F);
% X is the I x J x K array unfolded to an I x JK matrix
% DimX = [I J K]
% F is the number of factors to fit
% An optional parameter may be given to enforce which
% mode is to be compressed to dimension two
%
% Copyright 1998
% Rasmus Bro, KVL
% rb@kvl.dk


DontShowOutput = 1;

%rearrange X so smallest dimension is in first mode


if nargin<4


  [a,SmallMode] = min(DimX);


  X = nshape(X,DimX,SmallMode);


  DimX = DimX([SmallMode 1:SmallMode-1 SmallMode+1:3]);


  Fac   = [2 F F];


else


  X = nshape(X,DimX,SmallMode);


  DimX = DimX([SmallMode 1:SmallMode-1 SmallMode+1:3]);


  Fac   = [2 F F];


end





f=F;


if F==1;


  Fac   = [2 2 2];


  f=2;


end 





if DimX(1) < 2


  error(' The smallest dimension must be > 1')


end


if any(DimX(2:3)-Fac(2:3)<0)


  error(' This algorithm requires that two modes are of dimension not less the number of components')


end





% Compress data into a 2 x F x F array. Only 10 iterations are used since exact SL fit is insignificant; only obtaining good truncated bases is important


[Factors,Gt]=tucker(X,DimX,Fac,[0 0 0 0 NaN 10]);


[At,Bt,Ct]=fac2let(Factors,DimX,Fac);





% Fit GRAM to compressed data


[Bg,Cg,Ag]=gram(reshape(Gt(1,:),f,f),reshape(Gt(2,:),f,f),F);





% De-compress data and find A


BB = Bt*Bg;


CC = Ct*Cg;


AA = X*pinv(ppp(BB,CC)).';





if SmallMode == 1


  A=AA;


  B=BB;


  C=CC;


elseif SmallMode == 2 


  A=BB;


  B=AA;


  C=CC;


elseif SmallMode == 3


  A=BB;


  B=CC;


  C=AA;


end








if ~DontShowOutput


  fit = sum(sum(abs(X - AA*ppp(BB,CC).').^2));


  disp([' DTLD fitted raw data with a sum-squared error of ',num2str(fit)])


end

%********************************************************************************
function [Factors,G,ExplX,Xm]=tucker(X,DimX,Fac,Options,ConstrF,ConstrG,Factors,G);
%function [Factors,G,ExplX,Xm]=tucker(X,DimX,Fac[,Options[,ConstrF,[ConstrG[,Factors[,G]]]]]);
%
% $ Version 1.12 $ Date 14. Nov. 1999 $ Not compiled $
%
% Change: True LS unimodality now supported.
%
% This algorithm requires access to:
% 'fnipals' 'gsm' 'inituck' 'calcore'
% 'nmodel' 'nonneg' 'setopts' 'misssum'
% 'missmean' 't3core'
%
% See also:
% 'parafac' 'maxvar3' 'maxdia3' 'maxswd3'
%
% Copyright, 1998 - 
% This M-file and the code in it belongs to the holder of the
% copyrights and is made public under the following constraints:
% It must not be changed or modified and code cannot be added.
% The file must be regarded as read-only. Furthermore, the
% code can not be made part of anything but the 'N-way Toolbox'.
% In case of doubt, contact the holder of the copyrights.
%
% Claus A. Andersson
% Chemometrics Group, Food Technology
% Department of Food and Dairy Science
% Royal Veterinary and Agricultutal University
% Rolighedsvej 30, DK-1958 Frederiksberg, Denmark
% E-mail: claus@andersson.dk
%
% ---------------------------------------------------------           
%             The general N-way Tucker model
% ---------------------------------------------------------
%    
% [Factors,G,ExplX,Xm]=tucker(X,DimX,Fac[,Options[,ConstrF,[ConstrG[,Factors[,G]]]]]);
% [Factors,G,ExplX,Xm]=tucker(X,DimX,Fac);
%
% X        : The unfolded data.
% DimX     : Row-vector describing the dimensions of X.
% Fac      : Row-vector describing the number of factors
%            in each of the N modes. A '-1' (minus one)
%            will tell the algorithm not to estimate factors
%            for this mode, yielding a Tucker2 model.
%            Ex. [3 2 4]
% Options  : See parafac.
% ConstrF  : Constraints that must apply to 'Factors'.
%            Define a row-vector of size N that describes how
%            each mode should be treated.
%            '0' orthogonality (default)
%            '1' non-negativity
%            '2' unconstrained
%            '3' keep unchanged from users input 'Factors'.
%            '4' unimodality and non-negativity.
%            E.g.: [0 2 1] yields ortho in first mode, uncon in the second
%            and non-neg in the third mode.
%            Note: The algorithm uses random values if there are no
%            non-negative components in the iteration intermediates. Thus,
%            if non-negativity is applied, the iterations may be
%            non-monotone in minor sequences.
% ConstrG  : Constraints that must apply to 'G'.
%            '[]' or '0' will not constrain the elements of 'G'.
%            To define what core elements should be allowed, give a core that
%            is 1 (one) on all active positions and zero elsewhere - this boolean
%            core array must have the same dimensions as defined by 'Fac'.
%            If 'ConstrG'==3 the core is kept constant as defined by input. If the 
%            core is fixed, the intermediate outputs will no longer correspond to the
%            sum of squared core entries (would be constants)
%            they will reflect some iteration intermediates.
% Factors  : A row-vector containing the solutions.
% G        : Core array that matches the dimensions defined by 'Fac'.
% ExplX    :
% Xf       : Models predictions of the missing elements
%
% This algorithm applies to the general N-way case, so
% the unfolded X can have any number of dimensions. The
% principles of 'projections' and 'systematic unfolding 
% methodology (SUM)' are used in this algorithm to provide
% a fast approach - also for larger data arrays. This
% algorithm can handle missing values if denoted
% by NaN's. It can also be used to make TUCKER2 models by
% properly setting the elements of 'Fac' to -1.
%
% Note: When estimating a Tucker model on data using non-orthogonal factors,
%       the sum of square of the core may differ between models of the
%       same dataset. This is in order since the factors may
%       thus be correlated. However, the expl. var. should always be the same.
%      

format long
format compact
dbg=0;

if nargin==0,
   help('tucker.m');
   error(['Error calling ''tucker.m''. Since no input arguments were given, the ''help'' command was initiated.'])
   return;
end;
if nargin<3,
   help('tucker.m');
   error(['Error calling ''tucker.m''. At least three (3) input arguments must be given. Read the text above.'])
   return;
end;
if size(Fac,2)==1,
   help('tucker.m');
   error(['Error calling ''tucker.m''. ''Fac'' must be a row-vector.'])
end;    

% Initialize system variables
N=size(Fac,2);
Fac_orig=Fac;
finda=find(Fac==-1);
if ~isempty(finda),
   Fac(finda)=zeros(size(finda));
end;
FIdx0=cumsum([1 DimX(1:N-1).*Fac(1:N-1)]);
FIdx1=cumsum([DimX.*Fac]);
pmore=30;
pout=0;
Xm=[];
MissingExist=any(isnan(X(:)));
if MissingExist,
   IdxIsNans=find(isnan(X));
end;
SSX=misssum(misssum(X.^2));

if exist('Options'),
   Options_=Options;
else
   Options_=[0];
end;
% load noptiot3.mat;
Options = [1e-7;0;1;1;1;1000;1;0;1;160];
i=find(Options_);
Options(i)=Options_(i);
if isnan(Options(5)),
   prlvl = 0;
else 
   prlvl = 1;
end;
Options12=Options(1);
Options11=Options12*10;
Options21=Options(2);
Options31=Options(3);
Options41=Options(4);
Options51=Options(5);
Options61=Options(6);
Options71=Options(7);
Options81=Options(8);
Options91=Options(9);
Options101=Options(10);

if ~exist('ConstrF'),
   ConstrF=[];
end;
if isempty(ConstrF),
   ConstrF=zeros(size(DimX));
end;
if ConstrF==0 ,
   ConstrF=zeros(size(DimX));
end;

if ~exist('ConstrG')
   ConstrG=[];
end;
if isempty(ConstrG),
   ConstrG=0;
end;

if ~exist('Factors'),
   Factors=[];
end;

if ~exist('G'),
   G=[];
end;

%Give a status/overview
if prlvl>0,
   fprintf('\n\n');
   fprintf('=================   RESUME  &  PARAMETERS   ===================\n');
   fprintf('Array                 : %i-way array with dimensions (%s)\n',N,int2str(DimX));
   if any(Fac==0),
      fprintf('Model                 : (%s) TUCKER2 model\n',int2str(Fac));
   else
      fprintf('Model                 : (%s) TUCKER3 model\n',int2str(Fac));
   end;   
end

%Mth initialization
txt1=str2mat('derived by SVD (orthogonality constrained).');
txt1=str2mat(txt1,'derived by NIPALS (orthogonality constrained).');
txt1=str2mat(txt1,'derived by Gram-Schmidt (orthogonality constrained).');
txt1=str2mat(txt1,'This mode is not compressed/calculated, i.e., TUCKER2 model.');
txt1=str2mat(txt1,'derived by non-negativity least squares.');
txt1=str2mat(txt1,'derived by unconstrained simple least squares.');
txt1=str2mat(txt1,'unchanged, left as defined in input ''Factors''.');
txt1=str2mat(txt1,'derived by unimodality constrained regression.');
MethodO=1;
for k=1:N,
   UpdateCore(k)=1;
   if ConstrF(k)==0,
      if Fac(k)>0,
         if 0<DimX(k) & DimX(k)<=180,
            Mth(k)=1;
         end;
         if 180<DimX(k) & DimX(k)<=Inf,
            Mth(k)=3;
         end;
         if Fac(k)<=6 & 180<DimX(k),
            Mth(k)=2;
         end;
      end;
      UpdateWithPinv(k)=1; %Update with the L-LS-P-w/Kron approach
      CalcOrdinar(k)=1;
   end;
   if ConstrF(k)==1,
      Mth(k)=5; %nonneg
      MethodO=2; %use the flexible scheme
      UpdateCore(k)=1; %Update the core in this mode
      CalcOrdinar(k)=1;
   end;
   if ConstrF(k)==2,
      Mth(k)=6; %uncon
      MethodO=2; %use the flexible scheme
      UpdateCore(k)=1; %Update the core in this mode
      CalcOrdinar(k)=1;
   end;
   if ConstrF(k)==3,
      Mth(k)=7; %unchanged
      MethodO=2;
      UpdateCore(k)=1; %Update the core in this mode
      CalcOrdinar(k)=1;
   end;
   if ConstrF(k)==4,
      Mth(k)=8; %unimod
      MethodO=2; %use the flexible scheme
      UpdateCore(k)=1; %Update the core in this mode
      CalcOrdinar(k)=1;
   end;   
   if Fac_orig(k)==-1
      Mth(k)=4;
      UpdateCore(k)=0; %Do not update core for this mode
      CalcOrdinar(k)=1;
   end;
   if Options91>=1,
      if prlvl>0,
         if Mth(k)~=4,
            fprintf('Mode %i                : %i factors %s\n',k,Fac(k),txt1(Mth(k),:));
         else
            fprintf('Mode %i                : %s\n',k,txt1(Mth(k),:));
         end;
      end;
   end;
end;

UserFactors=1;
if isempty(Factors),
   UserFactors=0;
end;

usefacinput=0;
if MissingExist,
   if ~UserFactors
      [i j]=find(isnan(X));
      mnx=missmean(X)/3;
      mny=missmean(X')/3;
      n=size(i,1);
      for k=1:n,
         i_=i(k);
         j_=j(k);
         X(i_,j_) = mny(i_) + mnx(j_);
      end;
      mnz=(missmean(mnx)+missmean(mny))/2;
      p=find(isnan(X));
      X(p)=mnz;
   else
      usefacinput=1;
      Xm=nmodel(Factors,G,DimX,Fac_orig);
      X(IdxIsNans)=Xm(IdxIsNans);
   end;
   SSMisOld=sum(sum( X(IdxIsNans).^2 ));
   SSMis=SSMisOld;
end;

% Initialize the Factors by some method
UserFactors=1;
if isempty(Factors),
   Factors=inituck(X,DimX,Fac_orig,2,[]);
   UserFactors=0;
end;

% Initialize the core
Core_uncon=0;
Core_nonneg=0;
Core_cmplex=0;
Core_const=0;
G_cons=ConstrG;
if all(ConstrG(:)==1),
   ConstrG=0;
end;
if ConstrG==0,
   G=calcore(X,DimX,Fac_orig,Factors,[],1,MissingExist);   
   Core_uncon=1;
elseif prod(size(ConstrG)==[Fac(1) prod(Fac(2:N))]),
   tmpM2=1;
   for k=1:N;
      if Mth(k)==4,
         tmpM1=eye(DimX(k));
      else
         tmpM1=reshape(Factors(FIdx0(k):FIdx1(k)),DimX(k),Fac(k));
      end;
      tmpM2=ckron(tmpM2,tmpM1);
   end
   w=ConstrG(:);
   fwz=find(w==1);
   fwnn=find(w==2);
   fwfix=find(w==3);
   G=zeros(prod(Fac),1);
   G(fwz)=tmpM2(:,fwz)\X(:);
   enda=size(Fac,2); %!
   G=reshape(G,Fac(1),prod(Fac(2:enda)));
   Core_cmplex=1;
   MethodO=2;
   UpdateCore=2*ones(1,N);
elseif ConstrG==2,
   G=calcore(X,DimX,Fac_orig,Factors,[],1,MissingExist);   
   G(find(G<0))=0;
   Core_nonneg=1;
elseif ConstrG==3,
   Core_const=1;
end;   

if prlvl>0
   fprintf('Type of algorithm     : ');
   if MethodO==1,
      fprintf('Orthogonal projections.\n');
   elseif MethodO==2,
      fprintf('Flexible scheme.\n');
   end;
   fprintf('Core                  : ');
   if Core_cmplex==1 & Core_nonneg==0,
      fprintf('Unconstrained composite/sparse core.\n');
   elseif Core_cmplex==1 & Core_nonneg==1,
      fprintf('Non-negativity constrained and composite/sparse core.\n');
   elseif Core_const==1,
      fprintf('Fixed core.\n');
   else
      fprintf('Full unconstrained core.\n');
   end;
end;

if prlvl>0,
   if MissingExist,
      if Options91>=1,
         fprintf('Missing data          : Yes, 2 active loops (expectation maximization).\n');
         fprintf('                        %i values (%.2f%%) out of %i are NaNs/missing.\n',prod(size(IdxIsNans)),100*prod(size(IdxIsNans))/prod(size(X)),prod(size(X)));
         if usefacinput==0,
            fprintf('                        Missing values initialized from column and row means.\n');
         else
            fprintf('                        Missing values initialized from model based on the given input.\n');
         end;
         fprintf('Convergence crit. 1   : %.5g (relative) sum of sq. core elements (corrected for missing values).\n',Options12);
         fprintf('Convergence crit. 2   : %.5g (relative) sum of sq. of pred. missing values.\n',Options11);
         fprintf('Iteration limit       : %i is the maximum number of overall iterations.\n',Options61);
      end;
   else
      if Options91>=1,
         fprintf('Missing data          : No, 1 active loop.\n');
         fprintf('Convergence crit. 1   : %.5g (relative) sum of sq. core elements.\n',Options12);
         fprintf('Iteration limit       : %i is the maximum number of overall iterations.\n',Options61);
      end;
   end;
   fprintf('\n');
   if MissingExist,
      str1=' Iter. 1  |  Corrected sum of   |  Sum of sq. miss.  |   Expl.  ';
      str2='     #    |  sq. core elements  |       values       |  var. [%]';
      fprintf('%s\n',str1);
      fprintf('%s\n\n',str2);
   else
      str1=' Iter. 1  |       Sum of        |   Expl.  ';
      str2='     #    |  sq. core elements  |  var. [%]';
      fprintf('%s\n',str1);
      fprintf('%s\n\n',str2);
   end;
end;
Conv_true=0;
if MethodO==1, %Can use the faster projection technique
   SSGOld=0;
   Converged2=0;
   it1=0;
   itlim1=0;
   t0=clock;
   while ~Converged2, 
      Converged1=0;
      while ~Converged1,
         it1=it1+1;   
         % Iterate over the modes
         for c=1:N,
            %Compress the data by projections
            if Mth(c)~=4,
               CurDimX=DimX;
               RedData=X;
               for k=1:N;
                  if k~=c,
                     if Mth(k)~=4,
                        kthFactor=reshape(Factors(FIdx0(k):FIdx1(k)),DimX(k),Fac(k));
                        RedData=kthFactor'*RedData;
                        CurDimX(k)=Fac(k);
                     else
                        RedData=RedData;
                     end,
                  end,
                  if k~=N,
                     newi=CurDimX(k+1);
                     newj=prod(CurDimX)/newi;
                  else
                     newi=CurDimX(1);
                     newj=prod(CurDimX)/newi;
                  end;
                  RedData=reshape(RedData',newi,newj);
               end;
               %Reshape to the proper unfolding
               for k=1:(c-1);
                  if k~=c,
                     newi=CurDimX(k+1);
                     newj=prod(CurDimX)/CurDimX(k+1);
                  else,
                     newi=CurDimX(1);
                     newj=prod(CurDimX)/CurDimX(1);
                  end;
                  RedData=reshape(RedData',newi,newj);
               end;
               %Find a basis in the projected space
               %...using the robust SVD
               if Mth(c)==1,
                  if MissingExist,
                     [U S V]=svd(RedData',0);
                     cthFactor=V(:,1:Fac(c));
                  else
                     [U S V]=svd(RedData',0);
                     cthFactor=V(:,1:Fac(c));
                  end;
               end;
               %...using the fast NIPALS
               if Mth(c)==2,
                  if MissingExist,
                     [cthFactor]=fnipals(RedData,Fac(c),reshape(Factors(FIdx0(c):FIdx1(c)),DimX(c),Fac(c)));
                  else
                     [cthFactor]=fnipals(RedData,Fac(c),reshape(Factors(FIdx0(c):FIdx1(c)),DimX(c),Fac(c)));
                  end;
               end;
               %...using simplified continuous Gram-Schmidt orthogonalization
               if Mth(c)==3,
                  if MissingExist,
                     TempMat=RedData*RedData';
                     cthFactor=reshape(Factors(FIdx0(c):FIdx1(c)),DimX(c),Fac(c));
                     for i=1:2,
                        [cthFactor]=gsm(TempMat*cthFactor);
                     end;
                  else
                     TempMat=RedData*RedData';
                     cthFactor=reshape(Factors(FIdx0(c):FIdx1(c)),DimX(c),Fac(c));
                     for i=1:2,
                        [cthFactor]=gsm(TempMat*cthFactor);
                     end;
                  end;
               end;
               %...this is void (no compression for this mode)
               if Mth(c)==4,
               end;
               %...this is void (Keep factors unchanged)
               if Mth(c)==7,
               end;
               %Update the 'Factors' with the current estimates
               if Mth(c)~=4 & Mth(c)~=7
                  Factors(FIdx0(c):FIdx1(c))=cthFactor(:)';
               end;
            end;
         end;
         
         if ~Core_const & Core_uncon==1 & Core_nonneg==0,
            G=calcore(X,DimX,Fac_orig,Factors,[],1,MissingExist);
         elseif Core_nonneg==1,
            g=T3core(X,DimX,Fac,Factors(:),0,1);
            G=reshape(g,Fac(1),prod(Fac(2:N)));
         else
            tmpM2=1;
            for k=1:N;
               if Mth(k)==4,
                  tmpM1=eye(DimX(k));
               else
                  tmpM1=reshape(Factors(FIdx0(k):FIdx1(k)),DimX(k),Fac(k));
               end;
               tmpM2=ckron(tmpM2,tmpM1);
            end
            G=G(:);
            G(fwz)=tmpM2(:,fwz)\X(:);
            enda=size(Fac,2);
            G=reshape(G,Fac(1),prod(Fac(2:enda)));
         end;
         
         SSG=sum(sum(G.^2));
         if MissingExist,
            SSG=SSG-SSMis;
         end;
         if abs(SSG-SSGOld)<Options12*SSGOld,
            Converged1=1;
         end;
         if it1>=Options61,
            itlim1=1;
            Converged1=1;
            Converged2=1;
         end;
         SSGOld=SSG;
         js=0;
         %Save on time count
%         if Options101>0 & (etime(clock,t0)>Options101),
%            save('temp.mat','Factors','G','DimX','Fac');
%            t0=clock;
%            js=1;
%         end;
         %Save on iteration count
         %if (Options101<0) & (mod(it1,abs(Options101))==0),
%         keval=it1/Options51;
%         if (Options101<0) & ( abs( keval - floor(keval) ) <=eps),
%            save('temp.mat','Factors','G','DimX','Fac');
%            js=1;
%         end;
         %if mod(it1,Options51)==0 | it1==1  | js==1,
         keval=it1/Options51;
         if (abs( keval - floor(keval) ) <=eps) | it1==1  | js==1, %Matlab 4.2 comp.
            Xm=nmodel(Factors,G,DimX,Fac_orig);
            
            if MissingExist,
               X(IdxIsNans)=Xm(IdxIsNans);
               SSMis=sum(sum( Xm(IdxIsNans).^2 ));
               if abs(SSMis-SSMisOld)<Options11*SSMisOld,
                  Converged2=1;
               end;
               SSMisOld=SSMis;
            else
               Converged2=1;
            end;
            ExplX=100*(1-sum(sum((X-Xm).^2))/SSX);
            pout=pout+1;
            if pout>pmore,
               if prlvl > 0,
                  fprintf('%s\n',str1);
                  fprintf('%s\n',str2);
               end;
               pout=0;
            end;
            
            if prlvl>0,
               if MissingExist,
                  fprintf(' %6i       %14.3f     %14.3f         %8.4f',it1,SSG,SSMis,ExplX);
               else
                  fprintf(' %6i        %14.3f      %8.4f',it1,SSG,ExplX);
               end;
%               if js,
%                  fprintf(' - saved to ''temp.mat'' \n')
%               else
%                  fprintf('\n')
%               end;
            end;
         end;
      end; %Inner loop
   end; %Outer loop
   if prlvl>0,
      if itlim1==0,
         fprintf('   Stopped. Convergence criteria reached.\n');
      else
         fprintf('   Stopped. Iteration limits reached in model and expectation loops.\n');
      end;      
      if MissingExist,
         fprintf(' %6i       %14.3f     %14.3f         %8.4f',it1,SSG,SSMis,ExplX);
      else
         fprintf(' %6i        %14.3f      %8.4f',it1,SSG,ExplX);
      end;
   end;
%   if Options101~=0,
%      save('temp.mat','Factors','G','DimX','Fac');
%      if prlvl>0,
%         fprintf(' - saved to ''temp.mat'' \n')
%      end;
%   else
%      if prlvl>0,
%         fprintf('\n')
%      end;
%   end;
   
elseif MethodO==2, %Must use slower but more general schemes
   
   SSGOld=0;
   OldFactors=0*Factors;
   Converged2=0;
   it1=0;
   t0=clock;
   itlim1=0;
   while ~Converged2, 
      Converged1=0;
      while ~Converged1,
         it1=it1+1;   
         %Iterate over the modes
         for c=1:N,
            faclist1=[N:-1:1 N:-1:1];
            faclist=faclist1(N-c+2:N-c+2+(N-2));
            tmpM2=1;
            tmpM2Pinv=1;
            for k=1:N-1;
               if Mth(faclist(k))==4,
                  tmpM1=eye(DimX(faclist(k)));
               else
                  tmpM1=reshape(Factors(FIdx0(faclist(k)):FIdx1(faclist(k))),DimX(faclist(k)),Fac(faclist(k)));
               end;
               if CalcOrdinar(c)==1,
                  tmpM2=ckron(tmpM2,tmpM1');
               end
            end
            %Estimate Factors for the cth way
            %...this is void (no compression for this mode)
            if any(Mth(c)==[1 2 3]),
               tmpM4=G*tmpM2;
               if MissingExist,
                  %cthFactor=(X*tmpM4')/((tmpM4*X'*X*tmpM4')^(1/2));
                  [U S V]=svd(tmpM4*X'*X*tmpM4',0);
                  mS=min(size(S));
                  Sm=S;
                  Sm(1:mS,1:mS)=diag(1./sqrt(diag(S(1:mS,1:mS))));
                  pinvm=U*Sm*V';
                  cthFactor=X*tmpM4'*pinvm;
               else
                  %cthFactor=(X*tmpM4')/((tmpM4*X'*X*tmpM4')^(1/2));
                  [U S V]=svd(tmpM4*X'*X*tmpM4',0);
                  mS=min(size(S));
                  Sm=S;
                  Sm(1:mS,1:mS)=diag(1./sqrt(diag(S(1:mS,1:mS))));
                  pinvm=U*Sm*V';
                  cthFactor=X*tmpM4'*pinvm;
               end;
            end;
            if Mth(c)==4,
            end;
            if Mth(c)==5, %Nonneg
               tmpM3=reshape(Factors(FIdx0(c):FIdx1(c)),DimX(c),Fac(c));
               if it1==1,
                  %tmpM3(find(tmpM3<0))=0;
                  i__=find(tmpM3<0);
                  if ~isempty(i__),
                     tmpM3(i__)=zeros(1,length(i__));
                  end;
               end;
               if CalcOrdinar(c) == 1,
                  tmpM4=G*tmpM2;
                  if dbg, ss1=sum(sum( (X-tmpM3*tmpM4).^2 ));end;
                  [cthFactor,SS]=nonneg(X,tmpM4,tmpM3);
                  if dbg, ss2=sum(sum( (X-cthFactor*tmpM4).^2 ));
                     fprintf('Nonng report (Ordi) %15.8d  %15.8d\n',ss1,ss2); end;
               end;
            end;
            if Mth(c)==6, %Uncon
               cthFactor=reshape(Factors(FIdx0(c):FIdx1(c)),DimX(c),Fac(c));
               if CalcOrdinar(c) == 1,
                  M_=G*tmpM2;
                  if dbg, ss1=sum(sum( (X-cthFactor*G*tmpM2).^2 ));end;
                  cthFactor=X/M_;
                  if dbg, ss2=sum(sum( (X-cthFactor*G*tmpM2).^2 ));
                     fprintf('Uncon report (Ordi) %15.8d  %15.8d\n',ss1,ss2);end;
               end;
            end;
            if Mth(c)==7, %Not updated
            end;
            if Mth(c)==8, %Unimodality
               tmpM3=reshape(Factors(FIdx0(c):FIdx1(c)),DimX(c),Fac(c));
               if it1==1,
                  %tmpM3(find(tmpM3<0))=0;
                  i__=find(tmpM3<0);
                  if ~isempty(i__),
                     tmpM3(i__)=zeros(1,length(i__));
                  end;
               end;
               if CalcOrdinar(c) == 1,
                  tmpM4=G*tmpM2;
                  if dbg, ss1=sum(sum( (X-tmpM3*tmpM4).^2 ));end;
                  cthFactor = unimodal(tmpM4',X');
                  if dbg, ss2=sum(sum( (X-cthFactor*tmpM4).^2 ));fprintf('Unimod report (Ordi) %15.8d  %15.8d\n',ss1,ss2); end;
               end;
            end;
            
            
            %Update 'Factors' with the current estimates
            if Mth(c)~=4 & Mth(c)~=7
               cn=sum(cthFactor.^2);
               for i=1:Fac(c);
                  if it1<=10 & cn(i)<eps,
                     cthFactor(:,i)=rand(size(cthFactor,1),1);
                  end;
               end;
               if Core_const,
                  if c>1
                     cthFactor=normit(cthFactor);
                  end;
               else
                  cthFactor=normit(cthFactor);
               end;
               Factors(FIdx0(c):FIdx1(c))=cthFactor(:)';
            end;
            
            %Estimate the new core after each SUBiteration
            CoreupdatedInner=0;
            if ~Core_const
               if UpdateCore(c)==1,
                  tmpM3=reshape(Factors(FIdx0(c):FIdx1(c)),DimX(c),Fac(c));
                  if CalcOrdinar(c) == 1,
                     if dbg, ss1=sum(sum( (X-tmpM3*G*tmpM2).^2 ));end;
                     G=tmpM3\(X/tmpM2);
                     if dbg, ss2=sum(sum( (X-tmpM3*G*tmpM2).^2 ));
                        fprintf('Core report  (Ordi) %15.8d  %15.8d\n',ss1,ss2);end;
                  end;
                  CoreupdatedInner=1;
               end;
               if UpdateCore(c)==2,
                  G=zeros(Fac(c),prod(Fac(nsetdiff(1:N,c))));
                  tmpM2=1;
                  for k=[(c-1):-1:1 N:-1:c];
                     if Mth(k)==4,
                        tmpM1=eye(DimX(k));
                     else
                        tmpM1=reshape(Factors(FIdx0(k):FIdx1(k)),DimX(k),Fac(k));
                     end;
                     tmpM2=ckron(tmpM2,tmpM1);
                  end
                  G=G(:);
                  fwz=find(G_cons==1);
                  G(fwz)=tmpM2(:,fwz)\X(:);
                  G=reshape(G,Fac(c),prod(Fac(nsetdiff(1:N,c))));
                  CoreupdatedInner=1;
               end;
            end;
            
            %Reshape to the next unfolding
            if c~=N,
               newix=DimX(c+1);
               newjx=prod(DimX)/DimX(c+1);
               newig=Fac(c+1);
               newjg=prod(Fac)/Fac(c+1);
            else
               newix=DimX(1);
               newjx=prod(DimX)/DimX(1);
               newig=Fac(1);
               newjg=prod(Fac)/Fac(1);
            end;
            X=reshape(X',newix,newjx);
            G=reshape(G',newig,newjg);
            if length(G_cons(:))>1,
               G_cons=reshape(G_cons',newig,newjg);
            end;
         end;
         
         %Estimate the new core after each MAIN iteration
         if CoreupdatedInner==0,
            if ~Core_const & Core_cmplex==0,
               if Core_nonneg==1,
                  g=t3core(X,DimX,Fac,Factors,0,1);
                  G=reshape(g,Fac(1),prod(Fac(2:N)));
               elseif Core_nonneg==0,
                  G=calcore(X,DimX,Fac,Factors,[],0,MissingExist);
               end
            end;
         end;
         CoreupdatedInner=0;
         
         if ~Core_const
            SSG=sum(sum(G.^2));
            if MissingExist,
               SSG=SSG-SSMis;
            end;
            if abs(SSG-SSGOld)<Options12*SSGOld,
               Converged1=1;
            end;
            if it1>=Options61,
               Converged1=1;
               Converged2=1;
               itlim1=1;
            end;
            SSGOld=SSG;
         else
            SSF=sum(sum((Factors-OldFactors).^2));
            if SSF<Options12*sum(sum(Factors.^2));
               Converged1=1;
            end;
            if it1>=Options61,
               Converged1=1;
               Converged2=1;
               itlim1=1;
            end;
            OldFactors=Factors;
            SSG=SSF;
         end;
         
         js=0;
%         if Options101>0 & (etime(clock,t0)>Options101),
%            save('temp.mat','Factors','G','DimX','Fac');
%            t0=clock;
%            js=1;
%         end;
         %if Options101<0 & mod(it1,abs(Options101))==0,
%         keval=it1/Options101;
%         if (Options101<0) & (abs( keval - floor(keval) ) <=eps), %Matlab 4.2 comp.
%            save('temp.mat','Factors','G','DimX','Fac');
%            js=1;
%         end;
         %if mod(it1,Options51)==0 | it1==1 | js==1,
         keval=it1/Options51;
         if (abs( keval - floor(keval) ) <=eps) | it1==1  | js==1, %Matlab 4.2 comp.
            Xm=nmodel(Factors,G,DimX,Fac_orig);
            if MissingExist,
               X(IdxIsNans)=Xm(IdxIsNans);
               SSMis=sum(sum( Xm(IdxIsNans).^2 ));
               if abs(SSMis-SSMisOld)<Options11*SSMisOld,
                  Converged2=1;
               end;
               SSMisOld=SSMis;
            else
               Converged2=1;
            end;
            ExplX=100*(1 - sum(sum((X-Xm).^2))/SSX );
            pout=pout+1;
            if pout>pmore,
               if prlvl>0,
                  fprintf('%s\n',str1);
                  fprintf('%s\n',str2);
               end;
               pout=0;
            end;              
            if prlvl>0,
               if MissingExist,
                  fprintf(' %6i       %14.3f     %14.3f         %8.4f',it1,SSG,SSMis,ExplX);
               else
                  fprintf(' %6i        %14.3f      %8.4f',it1,SSG,ExplX);
               end;
%               if js,
%                  fprintf(' - saved to ''temp.mat'' \n')
%               else
%                  fprintf('\n')
%               end;
            end;
         end;
      end; %Inner loop
   end; %Outer loop
   if prlvl>0,
      if itlim1==0,
         fprintf('   Stopped. Convergence criteria reached.\n');
      else
         fprintf('   Stopped. Iteration limits reached in model and expectation loops.\n');
      end;      
      if MissingExist,
         fprintf(' %6i       %14.3f     %14.3f         %8.4f',it1,SSG,SSMis,ExplX);
      else
         fprintf(' %6i        %14.3f      %8.4f',it1,SSG,ExplX);
      end;
   end;
%   if Options101~=0,
%      save('temp.mat','Factors','G','DimX','Fac');
%      if prlvl>0,
%         fprintf(' - saved to ''temp.mat'' \n')
%      end;
%   else
%      if prlvl>0,
%         fprintf('\n')
%      end;
%   end;
end; %Outer loop

if MissingExist,
   Xf=Xm(IdxIsNans);
end;

Factors=Factors';
format
%***************************************************************************************************
function [Factors]=inituck(X,DimX,Fac,MthFl,IgnFl)
% function [Factors]=inituck(X,DimX,Fac,MthFl,IgnFl)
%
% 'inituck.m'
% $ Version 1.00 $ Date 24. May 1998 $ Not compiled $
%
% This algorithm requires access to:
% 'gsm' 'fnipals' 'missmult' 'missmean'
%
% Copyright
% Claus A. Andersson 1995-1998
% Chemometrics Group, Food Technology
% Department of Food and Dairy Science
% Royal Veterinary and Agricultutal University
% Rolighedsvej 30, T254
% DK-1958 Frederiksberg
% Denmark
% Phone  +45 35283502
% Fax    +45 35283245
% E-mail claus@andersson.dk
%
% ---------------------------------------------------------
%        Initialize Factors for the Tucker3 model
% ---------------------------------------------------------
%
% [Factors]=inituck(X,DimX,Fac,MthFl,IgnFl);
% [Factors]=inituck(X,DimX,Fac);
%
% X        : The unfolded data.
% DimX     : Vector describing the dimensions of X.
% Fac      : Vector describing the number of factors
%            in each of the N modes.
% MthFl    : Method flag indicating what kind of
%            factors you want to initiate Factors with:
%            '1' : Random values, orthogonal
%            '2' : Normalized singular vectors, orthogonal
%            '3' : SVD with successive projections 
% IgnFl    : This feature is only valid with MthFl==2.
%            If specified, these mode(s) will be ignored,
%            e.g. IgnFl=[1 5] or IgnFl=[3] will
%            respectively not initialize modes one and 
%            five, and mode three.
% Factors  : Contains, no matter what method, orthonormal
%            factors. This is the best general approach to
%            avoid correlated, hence ill-posed, problems.
%
% The task of this initialization program is to find acceptable
% guesses to be used as starting point in the 'TUCKER.M' program.
% Note that it IS possible to initialize the factors to have
% more columns than rows, since this may be required by some
% models. If this is required, the 'superfluos' 
% columns will be random and orthogonal.
% This algorithm automatically arranges the sequence of the
% initialization to minimize time and memory consumption.
% If you get a warning from a NIPALS algorithm about convergence has
% not been reached, you can simply ignore this. With regards 
% to initialization this is not important as long as the
% factors being returned are in the range of the eigensolutions.

format long
format compact

MissingExist=any(isnan(X(:)));

% Initialize system variables
N=size(Fac,2);
FIdx0=zeros(1,N);
FIdx1=zeros(1,N);
latest=1;
for c=1:N,
    if Fac(c)==-1,
        FIdx0(c)=0;
    else
        FIdx0(c)=latest;
        latest=latest+Fac(c)*DimX(c);
        FIdx1(c)=latest-1;
    end;
end;

% Check inputs
if ~exist('IgnFl'),
    IgnFl=[0];
end;

%Random values
if MthFl==1,
    for c=1:N,
        A=orth(rand( DimX(c) , min([Fac(c) DimX(c)]) ));
        B=[A orth(rand(DimX(c),Fac(c)-DimX(c)))]; 
        Factors(FIdx0(c):FIdx1(c))=B(:)';
    end;
end;

%Singular vectors
%Factors=rand(1,sum(~(Fac==-1).*DimX.*Fac)); %Matlab 4.2 compatibility
Factors=rand(1,sum((Fac~=-1).*DimX.*Fac)); %Matlab 4.2 compatibility
if MthFl==2 | MthFl==3 
    
    %Remove, in a fast way, the missing values by
    %approximations as means of columns and rows
    if MissingExist,
        [i j]=find(isnan(X));
        mnx=missmean(X)/3;
        mny=missmean(X')/3;
        n=size(i,1);
        for k=1:n,
            i_=i(k);
            j_=j(k);
            X(i_,j_) = mny(i_) + mnx(j_);
        end;
        mnz=(missmean(mnx)+missmean(mny))/2;
        p=find(isnan(X));
        X(p)=mnz;
    end;
    
    [A Order]=sort(Fac);
    RedData=X;
    CurDimX=DimX;
    for k=1:N,
        c=Order(k);
        if Fac(c)>0,
            for c1=1:c-1;
                newi=CurDimX(c1+1);
                newj=prod(CurDimX)/CurDimX(c1+1);
                RedData=reshape(RedData',newi,newj);
            end;
            Op=0;
            if Op==0 & Fac(c)<=5 & (10<min(size(RedData)) & min(size(RedData))<=120),
                %Need to apply NIPALS
                A=reshape(Factors(FIdx0(c):FIdx1(c)),DimX(c),Fac(c));
                A=fnipals(RedData,min([Fac(c) DimX(c)]),A);
                B=[A orth(rand(DimX(c),Fac(c)-DimX(c)))];
                Factors(FIdx0(c):FIdx1(c))=B(:)';
                Op=1;
            end;
            if Op==0 & (120<min(size(RedData)) & min(size(RedData))<Inf),
                %Need to apply Gram-Schmidt
                C=RedData*RedData';
                A=reshape(Factors(FIdx0(c):FIdx1(c)),DimX(c),Fac(c));
                for i=1:3,
                    A=gsm(C*A);
                end;
                B=[A orth(rand(DimX(c),Fac(c)-DimX(c)))];
                Factors(FIdx0(c):FIdx1(c))=B(:)';
                Op=1;
            end;
            if Op==0 & (0<min(size(RedData)) & min(size(RedData))<=120),
                %Small enough to apply SVD
                [U S A]=svd(RedData',0);
                A=A(:,1:min([Fac(c) DimX(c)]));
                B=[A orth(rand(DimX(c),Fac(c)-DimX(c)))];
                Factors(FIdx0(c):FIdx1(c))=B(:)';
                Op=1;
            end;
            CurDimX(c)=min([Fac(c) DimX(c)]);
            RedData=A'*RedData;
            %Examine if re-ordering is necessary
            if c~=1,
                for c1=c:N,
                    if c1~=N,
                        newi=CurDimX(c1+1);
                        newj=prod(CurDimX)/newi;
                    else
                        newi=CurDimX(1);
                        newj=prod(CurDimX)/newi;
                    end;
                    RedData=reshape(RedData',newi,newj);
                end;
            end;
        end;
    end;
end;
format
%*******************************************************************************************************
function [mm]=misssum(X,def)
%[mm]=misssum(X,def)
%
%This function calculates the sum of a matrix X.
%X may hold missing elements denoted by NaN's which
%are ignored.
%
%The result is standardized, that is, corrected for the lower
%number of contributing terms.
%
%Check that for no column of X, all values are missing
%
% Copyright
% Claus A. Andersson 1996-
% Chemometrics Group, Food Technology
% Department of Food and Dairy Science
% Royal Veterinary and Agricultutal University
% Rolighedsvej 30, DK-1958 Frederiksberg, Denmark
% E-mail: claus@andersson.dk

%Insert zeros for missing, correct afterwards
missidx = isnan(X);
i = find(missidx);
if ~isempty(i),
    X(i) = zeros(size(i));
end;

%Find the number of real(non-missing objects)
if min(size(X))==1,
   n_real=length(X)-sum(missidx);
   weight=length(X);
else
   n_real=size(X,1)-sum(missidx);
   weight=size(X,1);
end

i=find(n_real==0);
if isempty(i) %All values are real and can be corrected
   mm=weight*sum(X)./n_real;
else %There are columns with all missing, insert missing
   n_real(i)=1;
   mm=weight*sum(X)./n_real;
   mm(i)=i + NaN;
end
%************************************************************************************************
function [T,P]=fnipals(X,w,T)
% function [T,P]=fnipals(X,w,T)
%
% 'fnipals.m'
% $ Version 1.01 $ Date 18. June 1998 $ Not compiled $
%
% This algorithm requires the presence of:
% 'missmean.m' 
%
% Copyright
% Claus A. Andersson 1995-
% Chemometrics Group, Food Technology
% Department of Food and Dairy Science
% Royal Veterinary and Agricultutal University
% Rolighedsvej 30, T254
% DK-1958 Frederiksberg
% Denmark
% E-mail: claus@andersson.dk
%
% ----------------------------------------------------
%        Find eigenvectors according to NIPALS
% ----------------------------------------------------
%
% [T,P]=fnipals(X,w,T);
% [T,P]=fnipals(X,w);
%
% T is found so that X = T*P', s.t ||T||=1 and T'T=I
%
% X        : The matrix to be decomposed.
% w        : Number of factors to extract.
%            If w is high (perhaps>20) consider using SVD.
% T        : Initial guess of the solution, optional.
%            If T is not specified, a little time will
%            be used on finding orthogonal random 
%            starting values.
%
% You may want to calculate P afterwards by typing 'P=X*T'.
% Note that the T returned is orthonormal.
% Calculation of P is left of this implementation to save FLOP's.
% It handles missing values NaNs (very dispersed, less than 15%)
% If the problem is small enough you would prefer the SVD rather
% than NIPALS for finding T. NIPALS may be inaccurate when
% extracting too many factors, i.e., many more than the rank 
% of X. 

%scalar ConvLim WarnLim ItMax a b i

ConvLim=1e-12;
WarnLim=1e-4;
ConvLimMiss=100*ConvLim;
ItMax=1000;

filename='fnipals.m';

[a b]=size(X);

if (w>a | w>b) | w<1,
    help(filename);
    error(['Error in ' filename ': Number of factors to extract is invalid!'])
end;

np=isnan(X);
MissingExist=any(np);

if ~exist('T'),
    T=orth(randn(a,w));
end;

if exist('P'),
    P=[];
end;

if ~MissingExist
    if (size(T) == [a w]),
        if a>b,
            P=X'*T;
            l2=Inf;
            Z=X'*X;
            for i=1:w,
                p=P(:,i);
                d=1;
                it=0;
                while (d>ConvLim) & (it<ItMax),
                    it=it+1;
                    p=Z*p;
                    l1=sqrt(p'*p);
                    p=p/l1;
                    d=(l1-l2)^2;
                    l2=l1;
                end;
                P(:,i)=sqrt(l1)*p;
                Z=Z-P(:,i)*P(:,i)';
                WarnLim=sqrt(l1)/1000;
                if it>=ItMax & d>WarnLim,
                    disp('FNIPALS, High-X: Iterated up to the ItMax limit!')
                    disp('FNIPALS, High-X: The solution has not converged!')
                end;
            end;
            T=X*P;
        else
            P=[];
            l2=Inf;
            Z=X*X';
            for i=1:w,
                t=T(:,i); 
                d=1;
                it=0;
                while (d>ConvLim) & (it<ItMax),
                    it=it+1;
                    t=Z*t;
                    l1=sqrt(t'*t);
                    t=t/l1;
                    d=(l1-l2).^2;
                    l2=l1;
                end;
                T(:,i)=sqrt(l1)*t;
                Z=Z-T(:,i)*T(:,i)';
                WarnLim=sqrt(l1)/1000;
                if it>=ItMax & d>WarnLim,
                    disp('FNIPALS, Wide-X: Iterated up to the ItMax limit!')
                    disp('FNIPALS, Wide-X: The solution has not converged!')
                end;
            end;
        end;
        T=gsm(T);
    else
        error(['Error in ' filename ': Number of factors to extract is invalid!'])
    end;
else
    MissIdx=find(np);
    [i j]=find(np);
    mnx=missmean(X)/2;
    mny=missmean(X')/2;
    n=size(i,1);
    for k=1:n,
        i_i=i(k);
        j_j=j(k);
        X(i_i,j_j) = mny(i_i) + mnx(j_j);
    end;
    mnz=(missmean(mnx)+missmean(mny))/2;
    
    ssmisold=sum(sum( X(MissIdx).^2 ));
    sstotold=sum(sum( X.^2 ));
    ssrealold=sstotold-ssmisold;
    iterate=1;
    while iterate
        
        if (size(T) == [a w]),
            if a>b,
                P=X'*T;
                l2=Inf;
                Z=X'*X;
                for i=1:w,
                    p=P(:,i);
                    d=1;
                    it=0;
                    while (d>ConvLim) & (it<ItMax),
                        it=it+1;
                        p=Z*p;
                        l1=sqrt(p'*p);
                        p=p/l1;
                        d=(l1-l2)^2;
                        l2=l1;
                    end;
                    P(:,i)=sqrt(l1)*p;
                    Z=Z-P(:,i)*P(:,i)';
                    WarnLim=sqrt(l1)/1000;
                    if it>=ItMax & d>WarnLim,
                        disp('FNIPALS, High-X: Iterated up to the ItMax limit!')
                        disp('FNIPALS, High-X: The solution has not converged!')
                    end;
                end;
                T=X*P;
            else
                P=[];
                l2=Inf;
                Z=X*X';
                for i=1:w,
                    t=T(:,i); 
                    d=1;
                    it=0;
                    while (d>ConvLim) & (it<ItMax),
                        it=it+1;
                        t=Z*t;
                        l1=sqrt(t'*t);
                        t=t/l1;
                        d=(l1-l2).^2;
                        l2=l1;
                    end;
                    T(:,i)=sqrt(l1)*t;
                    Z=Z-T(:,i)*T(:,i)';
                    WarnLim=sqrt(l1)/1000;
                    if it>=ItMax & d>WarnLim,
                        disp('FNIPALS, Wide-X: Iterated up to the ItMax limit!')
                        disp('FNIPALS, Wide-X: The solution has not converged!')
                    end;
                end;
            end;
            T=gsm(T);
        else
            error(['Error in ' filename ': Number of factors to extract is invalid!'])
        end;
        
        P=X'*T;
        Xm=T*P';
        X(MissIdx)=Xm(MissIdx);
        ssmis=sum(sum( Xm(MissIdx).^2 ));
        sstot=sum(sum( X.^2 ));
        ssreal=sstot-ssmis;
        if abs(ssreal-ssrealold)<ConvLim*ssrealold & abs(ssmis-ssmisold)<ConvLimMiss*ssmisold,
            iterate=0;
        end;
        ssrealold=ssreal;
        ssmisold=ssmis;   
    end;
end;
T=gsm(T);

%************************************************************************************************
function [G]=calcore(X,DimX,Fac,Factors,Options,O,MissingExist);
%
% $ Version 1.01 $ Date 17. Sep. 1998 $ Not compiled $
%
% ----------------------------------------------------
%           Calculate the Tucker core
% ----------------------------------------------------
%
%	Copyright
%	Claus A. Andersson 1995-1997
%	Chemometrics Group, Food Technology
%	Department of Food and Dairy Science
%	Royal Veterinary and Agricultutal University
%	Rolighedsvej 30, T254
%	DK-1958 Frederiksberg
%	Denmark
%
%	Phone 	+45 35283502
%	Fax	   +45 35283245
%	E-mail	claus@andersson.dk
%
%	
% [G]=calcore(X,DimX,Fac,Factors,Options);
% [G]=calcore(X,DimX,Fac,Factors);
%
% This algorithm applies to the general N-way case, so
% the unfolded X can have any number of dimensions. The principles of
% 'projections' and 'systematic unfolding methodology (SUM)' are used
% in this algorithm so orthogonality is required.
% This algorithm can handle missing values in X and
% also allows for TUCKER2 models using the '-1' flag in 'Fac'.
% The variable 'Factors' must contain the stringed-out factors.

format compact
format long

% Initialize system variables
if length(Fac)==1,
    Fac=Fac*ones(size(DimX));
end;

Fac_orig=Fac;
i=find(Fac==-1);
Fac(i)=zeros(1,length(i));
N=size(Fac,2);
FIdx0=zeros(1,N);
FIdx1=zeros(1,N);
if ~exist('MissingExist')
    if sum(isnan(X(:)))>0,
        MissingExist=1;
    else
        MissingExist=0;
    end;
end;
FIdx0=cumsum([1 DimX(1:N-1).*Fac(1:N-1)]);
FIdx1=cumsum([DimX.*Fac]);
if ~exist('O') | isempty(O),
    O=1;
end;


if O, %means orthogonality
    CurDimX=DimX;
    RedData=X;
    for c=1:N,
        
        if Fac_orig(c)==-1,
            kthFactor=eye(DimX(c));
            CurDimX(c)=DimX(c);
        else
            kthFactor=reshape(Factors(FIdx0(c):FIdx1(c)),DimX(c),Fac(c));
            CurDimX(c)=Fac(c);
        end;      
        if MissingExist
            RedData=missmult(kthFactor',RedData);
        else
            RedData=kthFactor'*RedData;
        end;
        
        if c~=N,
            newi=CurDimX(c+1);
            newj=prod(CurDimX)/CurDimX(c+1);
        else
            newi=CurDimX(1);
            newj=prod(CurDimX)/CurDimX(1);
        end;
        
        RedData=reshape(RedData',newi,newj);
    end;
    G=RedData;
else %oblique factors
    
    LMatTmp=1;
    if Fac_orig(1)==-1,
        LMatTmp=eye(DimX(c));
    else
        LMatTmp=reshape(Factors(FIdx0(1):FIdx1(1)),DimX(1),Fac(1));
    end;    
    
    RMatTmp=1;
    for c=2:N,
        if Fac_orig(c)==-1,
            kthFactor=eye(DimX(c));
        else
            kthFactor=reshape(Factors(FIdx0(c):FIdx1(c)),DimX(c),Fac(c));
        end;    
        RMatTmp=ckron(kthFactor',RMatTmp);
    end;
    
    if MissingExist
        RedData=missmult(pinv(LMatTmp),X);
        RedData=missmult(RedData,pinv(RMatTmp));
    else
        RedData=LMatTmp\X;
        RedData=RedData/RMatTmp;
    end;
    
    G=RedData;
    
end;    

return

%************************************************************************************************
function [Xm]=nmodel(Factors,G,DimX,Fac,Om);
% function [Xm]=nmodel(Factors,G,DimX,Fac,Om);
%
% 'nmodel.m'
% $ Version 1.02 $ Date 17. Apr 1999 $ Not compiled $
%
% This algorithm requires access to:
% 'neye.m'
%
% ---------------------------------------------------------
%            Calculate a model from factors
% ---------------------------------------------------------
%
% Copyright
% Claus A. Andersson 1995-1999
% Chemometrics Group, Food Technology
% Department of Food and Dairy Science
% Royal Veterinary and Agricultutal University
% Rolighedsvej 30, T254
% DK-1958 Frederiksberg
% Denmark
% E-mail claus@andersson.dk
%
% [Xm]=nmodel(Factors,G,DimX,Fac);
%
% Factors  : The factors in the row-vector form. Use any factors from 
%            any model. 
% G        : The core array. If 'G' is not defined it is assumed
%            that a PARAFAC model is being established.
%            Use G = [] in the PARAFAC case.
% DimX     : Dimensions of the N-way array.
% Fac      : Dimensions of the core.
% Om       : Oblique mode.
%            'Om'=[] or 'Om'=0, means that orthogonal
%                   projections are requsted. (default)
%            'Om'=1 means that the factors are oblique.  
%            'Om'=2 means that the ortho/oblique is solved automatically.  
%                   This takes a little additional time.
% Xm       : The model with dimensions as defined in 'DimX'.
%
% Using the factors as they are (and the core, if defined) the general N-way model
% is calculated. 'Xm' will be the unfolding of the N-way array. 

if nargin<3,
    help nmodel
    fprintf('Since too few input arguments were defined, ''help nmodel'' was executed.\n');
    return
end;

if nargin==3, %Must be PARAFAC
    Fac=DimX;
    DimX=G;
    G=[];
end;

if ~exist('Om')
    Om=[];
end;

if isempty(Om)
    Om=0;
end;

if size(Fac,2)==1,
    Fac=Fac(1)*ones(1,size(DimX,2));
end;
N=size(Fac,2);

if size(DimX,2)>size(Fac,2),
    Fac=Fac*ones(1,size(DimX,2));
end;  
N=size(Fac,2);

Fac_orig=Fac;
i=find(Fac==-1);
if ~isempty(i)
    Fac(i)=zeros(1,length(i));
    Fac_ones(i)=ones(1,length(i));
end;
DimG=Fac;
i=find(DimG==0);
DimG(i)=DimX(i);

if isempty(G),
    G=neye(DimG);
end;   

if DimG(1)~=size(G,1) | prod(DimG(2:N))~=size(G,2),

    help nmodel

    fprintf('nmodel.m   : ERROR IN INPUT ARGUMENTS.\n');
    fprintf('             Dimension mismatch between ''Fac'' and ''G''.\n\n');
    fprintf('Check this : The dimensions of ''G'' must correspond to the dimensions of ''Fac''.\n');
    fprintf('             If a PARAFAC model is established, use ''[]'' for G.\n\n');
    fprintf('             Read the information above for information on arguments.\n');
    return;
end;

if sum(DimX.*Fac) ~= length(Factors),
    help nmodel
    fprintf('nmodel.m   : ERROR IN INPUT ARGUMENTS.\n');
    fprintf('             Dimension mismatch between the number of elements in ''Factors'' and ''DimX'' and ''Fac''.\n\n');
    fprintf('Check this : The dimensions of ''Factors'' must correspond to the dimensions of ''DimX'' and ''Fac''.\n');
    fprintf('             You may be using results from different models, or\n');
    fprintf('             You may have changed one or more elements in ''Fac'' or ''DimX'' after ''Factors'' have been calculated.\n\n');
    fprintf('             Read the information above for information on arguments.\n');
    return;
end;

FIdx0=cumsum([1 DimX(1:N-1).*Fac(1:N-1)]);
FIdx1=cumsum([DimX.*Fac]);

if Om==0,
    Orthomode=1;
end;

if Om==1,
    Orthomode=0;
end;

if Om==2,
    Orthomode=1;
    for c=1:N,
        if Fac_orig(c)~=-1,
            A=reshape(Factors(FIdx0(c):FIdx1(c)),DimX(c),Fac(c));
            AA=A'*A;
            ssAA=sum(sum(AA.^2));
            ssdiagAA=sum(sum(diag(AA).^2));
            if abs(ssAA-ssdiagAA) > 100*eps;
                Orthomode=0;
            end;
        end;
    end;
end;

if Orthomode==0,
    Zmi=prod(abs(Fac_orig(2:N)));
    Zmj=prod(DimX(2:N));
    Zm=zeros(Zmi,Zmj);
    DimXprodc0 = 1;
    Facprodc0 = 1;
    Zm(1:Facprodc0,1:DimXprodc0)=ones(Facprodc0,DimXprodc0);
    for c=2:N,
        if Fac_orig(c)~=-1,
            A=reshape(Factors(FIdx0(c):FIdx1(c)),DimX(c),Fac(c));
            DimXprodc1 = DimXprodc0*DimX(c);
            Facprodc1 = Facprodc0*Fac(c);
            Zm(1:Facprodc1,1:DimXprodc1)=ckron(A',Zm(1:Facprodc0,1:DimXprodc0));
            DimXprodc0 = DimXprodc1;
            Facprodc0 = Facprodc1;
        end;
    end;
    if Fac_orig(1)~=-1,
        A=reshape(Factors(FIdx0(1):FIdx1(1)),DimX(1),Fac(1));
        Xm=A*G*Zm;
    else 
        Xm=G*Zm;
    end;
elseif Orthomode==1,
    CurDimX=DimG;
    Xm=G;
    newi=CurDimX(2);
    newj=prod(CurDimX)/CurDimX(2);
    Xm=reshape(Xm',newi,newj);
    for c=2:N,
        if Fac_orig(c)~=-1,
            A=reshape(Factors(FIdx0(c):FIdx1(c)),DimX(c),Fac(c));
            Xm=A*Xm;
            CurDimX(c)=DimX(c);
        else
            CurDimX(c)=DimX(c);
        end;
        if c~=N,
            newi=CurDimX(c+1);
            newj=prod(CurDimX)/CurDimX(c+1);
        else,
				newi=CurDimX(1);
            newj=prod(CurDimX)/CurDimX(1);
        end;
        Xm=reshape(Xm',newi,newj);
    end;
    if Fac_orig(1)~=-1,
        A=reshape(Factors(FIdx0(1):FIdx1(1)),DimX(1),Fac(1));
        Xm=A*Xm;
    end;
end;    
%************************************************************************************************
function [X1,X2,X3,X4,X5,X6,X7,X8,X9,X10,X11,X12,X13,X14,X15,X16,X17]=nshape(X,DimX,f);

% $ Version 1.03 $ Date 18. July 1999 $ Not compiled $
% $ Version 1.031 $ Date 18. July 1999 $ Error in help figure and now outputs new DimX $ Not compiled $
%
% Copyright, 1998 - 
% This M-file and the code in it belongs to the holder of the
% copyrights and is made public under the following constraints:
% It must not be changed or modified and code cannot be added.
% The file must be regarded as read-only. Furthermore, the
% code can not be made part of anything but the 'N-way Toolbox'.
% In case of doubt, contact the holder of the copyrights.
%
% Rasmus Bro
% Chemometrics Group, Food Technology
% Department of Food and Dairy Science
% Royal Veterinary and Agricultutal University
% Rolighedsvej 30, DK-1958 Frederiksberg, Denmark
% Phone  +45 35283296
% Fax    +45 35283245
% E-mail rb@kvl.dk
%
%
% [Xf,DimXf] = nshape(X,DimX,f);
%
% Refolds an N-way array so that Xf is X with index
% f as row-index, and the remaining in succesive order. For an 
% I x J x K x L four-way array this means X1 is I x JKL, X2 is
% J x ÌKL, X3 is K x IJL, and X4 is L x IJK
%
%
%    K  _______             
%      /      /|           1      J     2·J    J·K
%     /______/ |         1  _____________________
%    |      |  |           |      |      |      |
%    |      | /    -->     |      |      |      |        f = (Mode) 1 (same as original array)
% I  |______|/          I  |______|______|______|
%           J
%
%                          1      I     2·I    K·I
%                        1  _____________________
%                          |      |      |      |
%                  -->     |      |      |      |        f = (Mode) 2
%                        J |______|______|______|
%
%  
%                          1      I     2·I    I·J
%                        1  _____________________
%                          |      |      |      |
%                  -->     |      |      |      |        f = (Mode) 3
%                        K |______|______|______|
%
%
% If the last input is not given all rearrangements are given.
% For a fourway array this would read
% [X1,X2,X3,X4]=nshape(X,DimX);
%
%	Copyright
%	Rasmus Bro & Claus A. Andersson 1995
%	Denmark
%	E-mail rb@kvl.dk

ord=chkpfdim(X,DimX,NaN);
elemen=prod(DimX);
if nargin==2
  do_it=ones(1,ord);
else
  do_it=zeros(1,ord);
  do_it(f)=1;
end

if do_it(1)==1
  X1=X;
end


% _____Make X2_____

if do_it(2)==1
  X2=X(:,1:DimX(2)).';
  for R2=DimX(2)+1:DimX(2):elemen/DimX(1)
    X2=[X2 X(:,R2:R2+DimX(2)-1).'];
  end
end

if ord>3

% _____Make X3 - Xord-1_____

for comp=3:ord-1
  if do_it(comp)==1
    xx=[];  % Denne kan opbygges til flere
    for R2=1:prod(DimX(2:comp-1)):prod(DimX(2:comp))
      x=[];
      for R3=R2:prod(DimX(2:comp)):prod(DimX(2:ord))
        x=[x reshape(X(:,R3:R3+prod(DimX(2:comp-1))-1),1,prod(DimX(1:comp-1)))];
      end % for
      xx=[xx;x];
    end
    eval(['X',num2str(comp),'=xx;']);
  end % for comp
end
end % if ord>3


% _____Make Xord_____

if do_it(ord)==1
  xx=[];
  for R3=1:elemen/(DimX(1)*DimX(ord)):elemen/DimX(1)
    xx=[xx; reshape(X(:,R3:R3+elemen/(DimX(1)*DimX(ord))-1),1,elemen/DimX(ord))];
  end % for
  eval(['X',num2str(ord),'=xx;']);
end

if nargin==3
   eval(['X1=X',num2str(f),';']);
   X2 = [DimX(f) DimX([1:f-1 f+1:ord])];
end

%************************************************************************************************
function AB=ppp(A,B);

% $ Version 1.02 $ Date 28. July 1998 $ Not compiled $
%
% Copyright, 1998 - 
% This M-file and the code in it belongs to the holder of the
% copyrights and is made public under the following constraints:
% It must not be changed or modified and code cannot be added.
% The file must be regarded as read-only. Furthermore, the
% code can not be made part of anything but the 'N-way Toolbox'.
% In case of doubt, contact the holder of the copyrights.
%
% Rasmus Bro
% Chemometrics Group, Food Technology
% Department of Food and Dairy Science
% Royal Veterinary and Agricultutal University
% Rolighedsvej 30, DK-1958 Frederiksberg, Denmark
% Phone  +45 35283296
% Fax    +45 35283245
% E-mail rb@kvl.dk
%
% The parallel proportional profiles product - triple-P product
% For two matrices with similar column dimension the triple-P product
% is ppp(A,B) = [kron(B(:,1),A(:,1) .... kron(B(:,F),A(:,F)]
% 
% AB = ppp(A,B);
%
% Copyright 1998
% Rasmus Bro
% KVL,DK
% rb@kvl.dk

[I,F]=size(A);
[J,F1]=size(B);

if F~=F1
   error(' Error in ppp.m - The matrices must have the same number of columns')
end

AB=zeros(I*J,F);
for f=1:F
   ab=A(:,f)*B(:,f).';
   AB(:,f)=ab(:);
end
%************************************************************************************************
function [A,B,C,D,E,F,G,H,I,J,K,L,M,N,O,P,Q,R,S,T,U,V,X,Y,Z]=fac2let(Factors,DimX,Fac,LongForm);

% $ Version 1.02 $ Date 28. July 1998 $ Not compiled $
%
% ----------------------------------------------------
%       Convert 'Factors' to component matrices
% ----------------------------------------------------
%
%	Copyright
%	Claus A. Andersson 1995-1997
%	Chemometrics Group, Food Technology
%	Department of Food and Dairy Science
%	Royal Veterinary and Agricultutal University
%	Rolighedsvej 30, T254
%	DK-1958 Frederiksberg
%	Denmark
%
%	Phone 	+45 35283500
%	Fax	+45 35283245
%	E-mail	claus@andersson.dk
%
%	
% [A,B,C]=fac2let(Factors,DimX,Fac);
% [A,B,C,D]=fac2let(Factors,DimX,Fac);
% [A,B,C,D,E]=fac2let(Factors,DimX,Fac);
%             .....
% [A,B,C,...,Z]=fac2let(Factors,DimX,Fac);
%
% This algorithm applies to the N-way case (2<N<25).
%
% If a fourth input is given a matrix will be calculated where
% the f'th column is the kronecker product of the f'th column
% of each loading matrix. This evidently only applies to models
% where the same number of factors are used for each mode.

if nargin<4
  Rp=DimX;
  Wp=Fac;
  if length(Wp)==1
     Wp=ones(1,length(DimX))*Wp;
  end

  if length(Factors)<sum(DimX.*Wp)
    error(' Too many components extracted')
  elseif length(Factors)~=sum(DimX.*Wp)
    disp([' Inconsistency in input parameters (maybe wrong number of components are extracted)'])
  end

  Cp=length(Rp(1,:));
  Txt='ABCDEFGHIJKLMNOPQRSTUVXYZ';
  FIdx0=cumsum([1 Rp(1:Cp-1).*Wp(1:Cp-1)]);
  FIdx1=cumsum([Rp.*Wp]);
  for c=1:Cp,
    str=[Txt(c) '='];
    str=[str 'reshape(Factors('];
    str=[str num2str(FIdx0(c))];
    str=[str ':'];
    str=[str num2str(FIdx1(c))];
    str=[str '),'];
    str=[str num2str(Rp(c))];
    str=[str ','];
    str=[str num2str(Wp(c))];
    str=[str ');'];
    %disp(str)
    eval(str)
  end;
else
  if any(Fac~=Fac(1))
    error(' The number of factors must be the same in every mode')
  end
  Fac=Fac(1);
  A=zeros(prod(DimX),Fac);
  for f=1:Fac
    L1=Factors(DimX(1)*(f-1)+1:DimX(1)*f);
    if length(DimX)>1
      L2=Factors(DimX(1)*Fac+DimX(2)*(f-1)+1:DimX(1)*Fac+DimX(2)*f);
      Z=kron(L2,L1);
      for i=3:length(DimX)
        L1=Factors(sum(DimX(1:i-1)*Fac)+DimX(i)*(f-1)+1:sum(DimX(1:i-1)*Fac)+DimX(i)*f);
        Z=kron(L1,Z);
      end
    else
     Z=L1;
    end
    A(:,f)=Z;
  end
end
%************************************************************************************************
function [E]=gsm(V);
% [E]=GSM(V);
% GS   Gram-Schmidt Method for orthogonalisation
%      An orthonormal basis spanning the columns of V is returned in E.
% 
%      This algorithm does not use pivoting or any other
%      stabilization scheme. For a completely safe orthogonalization
%      you should use 'ORTH()' though is may take triple the time.
%      'GSM()' is optimized for speed and requies only minimum storage
%      during iterations. No check of rank is performed on V!
%
%      Claus Andersson, 1996, KVL

[m n]=size(V);

%Allocate space for the basis
E=zeros(m,n);

%The first basis vector is taken directly from V
s=sqrt(sum(V(:,1).^2));
E(:,1)=V(:,1)/s;

%Find the other basis vectors as orthogonals to
%the already determined basis by projection
for k=2:n,
  f=V(:,k)-E(:,1:(k-1))*(E(:,1:(k-1))'*V(:,k));
  s=sqrt(sum(f.^2));
  if s<eps,
    E(:,k)=0*f;   %set to zeros
  else
    E(:,k)=f/s;   %normalize
  end;
end;
%************************************************************************************************
function [A,B,C]=gram(X1,X2,F);

% $ Version 1.02 $ Date 28. July 1998 $ Not compiled $
% $ Version 1.03 $ Date 22. February 1999 $ Not compiled $
%
% [A,B,C]=gram(X1,X2,F);
%
% cGRAM - Complex Generalized Rank Annihilation Method
% Fits the PARAFAC model directly for the case of a 
% three-way array with only two frontal slabs.
% For noise-free trilinear data the algorithm is exact.
% If input is not complex, similarity transformations
% are used for assuring a real solutions (Henk Kiers
% is thanked for providing the similarity transformations)
% 
% INPUTS:
% X1    : I x J matrix of data from observation one
% X2    : I x J matrix of data from observation two
% Fac   : Number of factors
% 
% OUTPUTS:
% A     : Components in the row mode (I x F)
% B     : Components in the column mode (J x F)
% C     : Weights for each slab; C(1,:) are the component 
%         weights for first slab such that the approximation
%         of X1 is equivalent to X1 = A*diag(C(1,:))*B.'
%
% Copyright 1998
% Rasmus Bro, KVL, DK
% rb@kvl.dk


  IsReal=0; % If complex data, complex solutions allowed.
  if all(isreal(X1))&all(isreal(X2))
     IsReal=1;
  end

  % Find optimal bases in F x F subspace
  [U,s,V]=svd(X1+X2);
  U=U(:,1:F);
  V=V(:,1:F);

  % Reduce to an F x F dimensional subspace
  S1=U'*X1*V;
  S2=U'*X2*V;

  % Solve eigenvalue-problem and sort according to size
  [k,l]=eig(S1\S2);
  l=diag(l);
  ii=abs(l)>eps;
  k=k(:,ii);
  l=l(ii);
  p=length(l);
  [l,ii]=sort(l);
  j=p:-1:1;
  l=l(j);
  l=diag(l);
  k=k(:,ii(j));
  k=k/norm(k);

  if IsReal % Do not allow complex solutions if only reals are considered
    T1=eye(F);
    T2=eye(F);
    [rhok,argk]=complpol(k);
    [rhol,argl]=complpol(diag(l));
    j=1;
    while j<=F
      if abs(imag(l(j,j)))<.00000001  % real eigenvalue
        if abs(imag(k(1,j)))>=.00000001 % complex eigenvector
          T1(j,j)=exp(i*argk(1,j));
        end;
      end;
      if abs(imag(l(j,j)))>=.00000001  % j-th and j+1-th are complex eigenvalues
        c=argk(1,j)+argk(1,j+1);
        T1(j,j)=exp(i*c/2);
        T1(j+1,j+1)=exp(i*c/2);
        T2(j:j+1,j:j+1)=[1 1;i -i];
        j=j+1;
      end;
      j=j+1;
    end;
    k=real(k/T1/T2);
    l=T2*T1*l/T1/T2;
    l=real(diag(diag(l)));
  end

  C(2,:)=ones(1,F);
  C(1,:)=diag(l)';
  A = U*S1*k;
  B=V/k';

C=(pinv(ppp(A,B))*[X1(:) X2(:)]).';
%************************************************************************************************
function [R,Y]=complpol(X);
% produces radius and angle for matrix of complex data
R=(real(X).^2+imag(X).^2).^.5;
A=X./R;
Y=real(log(A)/i);
%************************************************************************************************
function ord=chkpfdim(X,DimX,show);

% show == NaN => no text
%
% $ Version 1.02 $ Date 28. July 1998 $ Not compiled $

if nargin<3
   show=0;
end


% Find the order, i.e., number of ways
ord=length(DimX);

% Check if DimX corresponds to size of X
if DimX(1)~=size(X,1)|prod(DimX)/DimX(1)~=size(X,2)
  disp(' ')
  disp(' Size of array does not correspond to dimensions given in DimX')
  error(['disp('' The matrix input must be of size ',num2str(DimX(1)),' x ',num2str(prod(DimX)/DimX(1)),' if DimX is correctly given'')'])
end

if ~isnan(show)
  txt=[];
  for i=1:ord-1
    txt=[txt num2str(DimX(i)) ' x '];
  end
  txt=[txt num2str(DimX(ord))];
  disp([' The array is a ',num2str(ord),'-way array with'])
  disp([' dimensions: ' txt])
end
%************************************************************************************************
function [I,J,MinVal]=findmin(matrix);
% Find minimum value in a matrix and returns the co-ordinates and current value.
%
% I/O: [I,J,MinVal]=findmin(matrix);
%
% Henrik Toft Pedersen, 11-Oct-2000

matrix=squeeze(matrix);
MinVal=min(min(matrix));
[I,J]=find(MinVal==matrix);
%************************************************************************************************



function [conc,time,resi,offset] = exprelax(type,data,nexp,nplot)
%  EXPRELAX release version 1.4 for exponential curve fitting
%
%  Nonlinear curve fit of relaxation data using the Nelder-Mead
%  simplex algorithm for optimizing the non-linear parameters. The
%  linear parameters are least squares optimized in the function call.
%  T1 refers to the Inversion Recovery experiment.
%  
%  I/O:  [conc,time,resi,offset] = exprelax(type,data,nexp,nplot);
%
%  type = 1 :  T1 relaxation fitted to a single sample	(without baseline offset)
%  type = 2 :  T2 relaxation fitted on a single sample	(with baseline offset)
%  type = 3 :  T2 relaxation fitted to the entire matrix (with baseline offset)
%  type = 4 :  T2 relaxation fitted to a single sample   (without baseline offset)
%  type = 5 :  T2 relaxation fitted to the entire matrix (without baseline offset)
%  type = 6 :  T1 relaxation fitted to the entire matrix (without baseline offset)
%
%  data     :  The relaxation data ([time,intensity] as column vectors)
%  nexp     :  The number of components to be estimated
%
%  nplot = 0:  No plotting or screen output
%  nplot = 1:  Plot using linear time scale
%  nplot = 2:  Plot using logarithmic time scale
%
%  Søren Balling Engelsen &
%  Henrik Toft Pedersen 1998-2002
%
%  The Royal Veterinary and Agricultural University
%  Food Technology
%  Rolighedsvej 30
%  DK-1954 Frederiksberg C
%  Fax: +45 35 28 32 45

%  USES: TXfun

warning off
global fplot fstr MAXSnumber Plothandle Snumber t y

if (nargin < 4)
  nplot=0;
end;

if     type == 1,   fstr = 'T1fun';
elseif type == 2,   fstr = 'T2fun';
elseif type == 3,   fstr = 'T2funM';
elseif type == 4,   fstr = 'T2funNB';
elseif type == 5,   fstr = 'T2funMNB';
elseif type == 6,   fstr = 'T1funM';
else   disp('Time to take a break!!!!');return;
end;

fplot=nplot;	% fplot is used in error functions
% Arrange the relaxation data in global variables:
if (nplot < 2),       
  t = data(:,1);
  maxt = max(t);
  mint = min(t);
elseif (nplot == 2)
  tlog = log(data(:,1));		% axis used for logaritmich plotting
	maxt = max(tlog);
	mint = min(tlog);
  t = data(:,1);						% axis used for calculation - linear as usual
end;
if (type == 1) | (type == 2) | (type == 4)
  y = data(:,2);
  maxy = max(y);
  miny = min(y);
elseif (type == 3) | (type == 5) | (type == 6)
  y = data(:,2:end);
  maxy = max(max(y'));
  miny = min(max(y'));
end

% prepare plots
if (nplot > 0)
  cla reset;
  clf;
  tic;
  if (type == 1) | (type == 2) | (type == 4)
    fprintf('                ||F||      Offset');
    for i=1:nexp
      fprintf('    M(%i)       T(%i)     ',i,i);
    end;
    fprintf('\n');
  elseif (type == 3) | (type == 5) | (type == 6)
    fprintf('                ||F||     Offset');
    for i=1:nexp
      fprintf('   M(%i)mean     T(%i)    ',i,i);
    end;
    fprintf('\n');
  end
end;

% initializations
resi   = [];
offset = [];
conc   = [];
time   = [];
Tx     = [];
c      = [];

options=optimset('Display','off','TolX',0.1,'TolFun',1e-4,'MaxFunEvals',10000,'MaxIter',10000);

% exponential fitting
for k=1:nexp
  % ---- PLOT ----
  if (nplot > 0)
    subplot(nexp,2,(k*2)-1);
    hold on;
    if (nplot == 1)
      plot(t,y,'r','EraseMode','none');
    elseif (nplot == 2)
      plot(tlog,y,'r','EraseMode','none');
    end
    axis([mint maxt miny maxy]);
  	ylimits=[miny maxy];	% fixed y-range
    if (k == 1)
      if ~isempty(Snumber)		% if FITEXP.M is used for multiple sample analysis
		    subplot(nexp,2,1);
        title(['Input Data - # ', int2str(Snumber), ' of ' int2str(MAXSnumber)]);
      else
        title('Input Data');	% if EXPRELAX.M is used for single sample analysis
      end
    end;
    if (nplot == 1)
	    Plothandle = plot(t,y,'EraseMode','xor');
    elseif (nplot == 2)
	    Plothandle = plot(tlog,y,'EraseMode','xor');
    end
  end;
  % ---- END PLOT ----
  
  % ---- START VALUE ----
  if type==1											% Estimation of mono-exponential time constant
    Guessvalue=maxy-(1-2*exp(-1))*(maxy-miny);
    Guessvaluenumber=length(find(y < Guessvalue));
    lam = [Tx' (t(Guessvaluenumber)+t(Guessvaluenumber+1))/2]';
  elseif (type==2) | (type==4)		% Estimation of mono-exponential time constant
    Guessvalue=maxy-(1-exp(-1))*(maxy-miny);
    Guessvaluenumber=length(find(y > Guessvalue));
    lam = [Tx' (t(Guessvaluenumber)+t(Guessvaluenumber+1))/2]';	
  elseif (type==3) | (type==5)		% Estimation of mono-exponential time constant
    disp(['Factor number ',num2str(k),' # ',num2str(nexp)])
    meany = mean(y');
    Guessvalue=max(meany)-(1-exp(-1))*(max(meany)-min(meany));
    Guessvaluenumber=length(find(meany > Guessvalue));
    lam = [Tx' (t(Guessvaluenumber)+t(Guessvaluenumber+1))/2]';	
  elseif (type==6)                % Estimation of mono-exponential time constant
    meany = mean(y');
    Guessvalue=max(meany)-(1-2*exp(-1))*(max(meany)-min(meany));
    Guessvaluenumber=length(find(meany < Guessvalue));
    lam = [Tx' (t(Guessvaluenumber)+t(Guessvaluenumber+1))/2]';	
  end;
  
  [Tx,err,ExitFlag,OutPut] = fminsearch('TXfun',lam,options);
  
  % ---- PLOT ----
  if (nplot > 0)
    for i=1:k
 	    p1=[Tx(i) Tx(i)];		% Plots vertical line to show extracted time constants
   	  if (nplot == 2)			% Logaritmic plot
     		p1=log(p1);
      end;
 	    line(p1,ylimits);
    end;
  end;
  % ---- END PLOT ----
  
  % calculate linear parameters
  % not returned by function call
  % and fitted relaxation decay
  z=zeros(length(t),1);
  if (type==1)
    A = zeros(length(t),length(Tx));
    for j = 1:length(Tx)
      A(:,j) = 1-2*exp(-t/Tx(j));
    end;
    c = A\y;
    z = A*c;
  elseif (type==2)
    A = zeros(length(t),length(Tx));
    for j = 1:length(Tx)
      A(:,j) = exp(-t/Tx(j));
    end;
    A(:,length(Tx)+1) = 1.0;
    c = A\y;
    z = A*c;
  elseif (type==3)
		A = zeros(length(t),length(Tx));
		for j = 1:length(Tx)
		   A(:,j) = exp(-t/Tx(j));
		end;
		A(:,length(Tx)+1) = 1.0;
    c = A\y;
    z = A*c;
  elseif (type==4)
    A = zeros(length(t),length(Tx));
    for j = 1:length(Tx)
      A(:,j) = exp(-t/Tx(j));
    end;
    c = A\y;
    z = A*c;
  elseif (type==5)
		A = zeros(length(t),length(Tx));
		for j = 1:length(Tx)
		   A(:,j) = exp(-t/Tx(j));
		end;
    c = A\y;
		z = A*c;
  elseif (type==6)
    A = zeros(length(t),length(Tx));
    for j = 1:length(Tx)
      A(:,j) = 1-2*exp(-t/Tx(j));
    end;
    c = A\y;
		z = A*c;
  end;
  
  % ---- PLOT (resulting fit) ----
  if (nplot == 1)
    plot(t,z,'k:','EraseMode','none'); 
  elseif (nplot == 2)
    plot(tlog,z,'k:','EraseMode','none'); 
  end;
  % ---- END PLOT ----
  
  % ---- PRINTOUT ----
  if (nplot > 0)
    if (ExitFlag == 1)
      fprintf('Converged  ');
    else
      fprintf('No. of function calls: %i (number of iterations %i)\n',OutPut.funcCount,OutPut.iterations);
    end;
    if (type == 1)
      fprintf('%10.0f         -',err);
    elseif (type == 2)    % Baseline offset is only calculated if type==2
      fprintf('%10.0f%10.0f%',err, c(length(Tx)+1));
    elseif (type == 3)    % Baseline offset is only calculated if type==3
      fprintf('%10.0f%10.0f%',err, mean(c(length(Tx)+1)));
    elseif (type == 4)
      fprintf('%10.0f         -',err);
    elseif (type == 5)
      fprintf('%10.0f        - ',err);
    elseif (type == 6)
      fprintf('%10.0f        - ',err);
    end;
    for i=1:length(lam)
      fprintf('%10.0f %10.0f us',c(i),Tx(i)*1e6); % Time constants are printed as microseconds 
    end;                                          % assuming the input time axis to be in seconds
    fprintf('\n');
  end;
  
  if (type == 1)
    conc=[conc c'];
    time=[time Tx'];
    resi=[resi err'];
  elseif (type == 2)		% Baseline offset is only calculated if type==2
    conc=[conc c(1:end-1)']; 
    offset=[offset c(length(Tx)+1)'];
    time=[time Tx'];
    resi=[resi err'];
  elseif (type == 3)
    conc=[conc, c(1:end-1,:)']; 
    offset=[offset, c(length(Tx)+1,:)'];
    time=[time Tx'];
    fitted = exp(-t*(1./Tx'))*c(1:end-1,:) + ones(size(y))*diag(c(length(Tx)+1,:));
    resi=[resi sqrt(sum((y-fitted).^2))'];
  elseif (type == 4)
    conc=[conc c'];
    time=[time Tx'];
    resi=[resi err'];
  elseif (type == 5)
    conc=[conc, c']; 
    time=[time Tx'];
    fitted = exp(-t*(1./Tx'))*c;
    resi=[resi sqrt(sum((y-fitted).^2))'];
  elseif (type == 6)
    conc=[conc, c']; 
    time=[time Tx'];
    fitted = (1-2*exp(-t*(1./Tx')))*c;
    resi=[resi sqrt(sum((y-fitted).^2))'];
  end 

  % ---- END PRINTOUT ----
  
  % ---- PLOT RESIDUAL ----
  if (nplot > 0)
    subplot(nexp,2,k*2);
    if (nplot == 1)
      plot(t,(z-y),'r');
    elseif (nplot == 2)
      plot(tlog,(z-y),'r');
    end
    if (k == 1)
	    title('Residual')
      minerr=min((z-y));
      maxerr=max((z-y));
      amax=max([abs(minerr) abs(maxerr)]);
    end;
%    axis([mint maxt minerr maxerr]);    
    axis([mint maxt -amax amax]);    
    if k==nexp			% In order to be able to see the residual plot for NEXP components 
      drawnow
      pause(0.5)		% before figure is cleared and next sample is analysed
    end
  end;
  % ---- END PLOT RESIDUAL ----
  
end;

clear global fplot fstr Plothandle t y

if (nplot > 0)
   toc;
   hold off;
end;
echo off
warning on