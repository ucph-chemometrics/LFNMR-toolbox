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
else   disp('Time to take a break!!!!');, return;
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