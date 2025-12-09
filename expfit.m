function TXdata = expfit(fit,data,timein,nexp,val,Options);
% EXPFIT release version 1.5 for controlling EXPRELAX
%
% Exponential fitting of relaxation data. Time constants are sorte
% ascending order and the amplitudes sorted accordingly.
%
% TXexp = expfit(fit,data,time,nexp,val,Options);
%
%  fit = 1    T1-fit (for fitting Inversion Recovery data)
%  fit = 2    T2-fit (for fitting CPMG and FID relaxation data)
%  fit = 3    T2-fit on the entire matrix (with baseline offset)
%  fit = 4    T2-fit without baseline offset correction
%  fit = 5    T2-fit on the entire matrix (without baseline offset)
%  fit = 6    T1-fit on the entire matrix
%
%  data	      relaxation data arranged with samples in rows 
%  time       the corresponding time axis for the relaxation data. If time is 
%             empty ([]) the first row of the data matrix is used for time axis.
%
%  nexp       number of exponentials to fit
%
%  val = 0    no validation - the entire relaxation curve is used for fitting
%             (default if not specified)
%  val = X    splits data into X segments of equal size and uses uneven-numbered
%             segments for 'calibration' and even-numbered segments for 'validation'
%             i.e. for the calculation of error of fit (as outputted in the
%             'resi' variable).
%
%  Options(1) 0 no plotting or screen output (default if not specified)
%             1 plotting to screen on a linear time scale
%             2 plotting to screen on a logarithmic time scale
%
%  Options(2) If set to 1 appends fit to an existing temporary file (if routine has not 
%             terminated successfully) and analysis want to be continued (default is 0)
%
% E.g.    T2exp = expfit(2,data,time,3);
%
% Henrik Toft Pedersen, KVL/LMT, 05-Sep-2001
%
% USES: EXPRELAX, TXFUN

% Fitting of data
more off
warning off
t0 = clock;

if isempty(timein)==1
  timein=data(1,:)';
  data=data(2:end,:);
else
  if size(timein,1) < size(timein,2)
    timein = timein';
  end
end
if all(abs(diff(data(1,:),2)) < eps*1000) | (timein' == data(1,:))
  disp(['WARNING: The first row of the data matrix appears to hold the time axis!',char(13)...
        '         The line is removed from the matrix so that data=data(2:end,:).'])
  data = data(2:end,:);
end

if nargin<5
  val=0;
  nplot=0;
  cont=0;
elseif nargin<6
  nplot=0;
  cont=0;
else
  if length(Options)==1
    nplot=Options(1);
    cont=0;
  else
    nplot=Options(1);
    cont=Options(2);
  end
end

clear global
global Snumber;
global MAXSnumber;

% FIT DATA - START
I = size(data,1);
if (fit == 1) | (fit == 2) | (fit == 4)
  MAXSnumber = I;
elseif (fit == 3) | (fit == 5) | (fit == 6)
  MAXSnumber = 1;
end
if val > 0	% In case of validation, generate calibration and validation data
  nseg = val/2;
  val = floor(length(timein)/(2*nseg));
  CALvec = [];
  VALvec = [];
  for i = 1:nseg
	  CALvec = [CALvec,(2*val*(i-1)+1:2*val*(i-1)+val)];
    VALvec = [VALvec,(2*val*(i-1)+val+1:2*val*(i-1)+2*val)];
  end
  CALdata = data(:,CALvec);
  VALdata = data(:,VALvec);
  timeCAL  = timein(CALvec,1);
  timeVAL  = timein(VALvec,1);
end

for Snumber=1:MAXSnumber
  if (fit == 1) | (fit == 2) | (fit == 4)   % Single sample fit
    disp(['Sample number: ', int2str(Snumber), ' of ' int2str(MAXSnumber)]);
  end
  % Inseart selection inputdata for calibration
  if val > 0
    if (fit == 1) | (fit == 2) | (fit == 4)
		  inputdata = [timeCAL,CALdata(Snumber,:)'];
    elseif (fit == 3) | (fit == 5) | (fit == 6)
      inputdata = [timeCAL,CALdata'];
    end  
  else
    if (fit == 1) | (fit == 2) | (fit == 4)
  		inputdata = [timein,data(Snumber,:)'];
    elseif (fit == 3) | (fit == 5) | (fit == 6)
      inputdata = [timein,data'];
    end
  end
  
  [conc,time,residual,offset] = exprelax(fit,inputdata,nexp,nplot);
  
  if val > 0  % Calculate new residual for validation - START
    if (fit == 1) | (fit == 2) | (fit == 4)           % Single sample fit
  		for i=1:nexp
    	  amp=conc(sum(1:i)-(i-1):sum(1:i));
        tid=time(sum(1:i)-(i-1):sum(1:i));
        A = zeros(length(timeVAL),i);
        for j = 1:i
          A(:,j) = exp(-timeVAL/tid(j));
        end;
        if (fit==1) | (fit==4) | (fit==5) | (fit == 6)% No base line offset
          z = A*amp';
        elseif (fit==2) | (fit==3)                    % Base line offset
          z = A*amp' + offset(i);
        end
        residual(i) = norm(z-VALdata(Snumber,:)');
      end
    elseif (fit == 3) | (fit == 5) | (fit == 6)       % Matrix fit
  		for i=1:nexp
    	  amp=conc(:,sum(1:i)-(i-1):sum(1:i));
        tid=time(sum(1:i)-(i-1):sum(1:i));
        A = zeros(length(timeVAL),i);
        for j = 1:i
          A(:,j) = exp(-timeVAL/tid(j));
        end;
        if (fit==1) | (fit==4) | (fit==5) | (fit == 6)% No base line offset
          z = A*amp';
        elseif (fit==2) | (fit==3)                    % Base line offset
          z = A*amp' + offset(i);
        end
        residual(i) = norm(z-VALdata');
      end
    end
  end  % Calculate new residual for validation - END
  
  if (fit == 1) | (fit == 2) | (fit == 4)             % Single sample fit
    expdata(Snumber,:)=[residual,offset,conc,time];
  elseif (fit == 3) | (fit == 5) | (fit == 6)         % Matrix fit
    expdata=[residual,offset,conc,ones(I,sum(1:nexp))*diag(time)];
  end
end
% FIT DATA - END
[conc,time,offset,resi] = splitfit(fit,expdata);
for i=1:nexp
  [newTx,newamp] = sortfit(time{i},conc{i});
  time{i} = newTx;
  conc{i} = newamp;
end

TXdata.resi   = resi;
TXdata.offset = offset;
TXdata.conc   = conc;
TXdata.time   = time;

warning on
clear global Snumber;
disp(['Elapsed time = ',num2str(etime(clock,t0)),' seconds'])
disp('Program terminated successfully!');


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [newTx,newamp] = sortfit(Tx,amp)
%
%  This rutine will swap exponential fits according to 
%  decending order of the T2 og T1's
%
%  [newTx,newamp] = sortfit(Tx,amp);
%  
%	Søren Balling Engelsen, KVL-98, 18/8-98

[newTx,index]=sort(Tx,2);
[n,m]=size(Tx);
for i=1:n
   for j=1:m
      newamp(i,j)=amp(i,index(i,j));
   end;
end;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [conc,time,offset,resi] = splitfit(type,data);
% Splits the matrix returned by EXPFIT.M into arrays of 
% the individual "elements"
%
% type = 1 :  T1 relaxation fitted to a single sample	  (without baseline offset)
% type = 2 :  T2 relaxation fitted on a single sample	  (with baseline offset)
% type = 3 :  T2 relaxation fitted to the entire matrix (with baseline offset)
% type = 4 :  T2 relaxation fitted to a single sample   (without baseline offset)
% type = 5 :  T2 relaxation fitted to the entire matrix (without baseline offset)
% type = 6 :  T1 relaxation fitted to the entire matrix (without baseline offset)
%
% TXexp     either T1- or T2-data returned from EXPFIT.M
%
%
%I/O: [conc,time,offset,resi] = splitfit(type,TXexp);
%
%
% Henrik Toft Pedersen, 30-Jul-2001

options=optimset('Display','off','DiffMinChange',1,'DiffMaxChange',2);

if (type==1) | (type==4) | (type==5) | (type==6)
  Nexp = round(fminbnd(inline(['abs(Nexp+2*sum(1:Nexp)-',num2str(size(data,2)),')']),0,10,options));
  resi = data(:,1:Nexp);
  offset = nan;
  for i=1:Nexp
    conc{i} = data(:,Nexp+sum(1:i)-(i-1):Nexp+sum(1:i));
    time{i} = data(:,Nexp+sum(1:Nexp)+sum(1:i)-(i-1):Nexp+sum(1:Nexp)+sum(1:i));    
  end
elseif (type==2) | (type==3)
  Nexp = round(fminbnd(inline(['abs(2*Nexp+2*sum(1:Nexp)-',num2str(size(data,2)),')']),0,10,options));
  resi = data(:,1:Nexp);
  offset = data(:,Nexp+1:2*Nexp);
  for i=1:Nexp
    conc{i} = data(:,2*Nexp+sum(1:i)-(i-1):2*Nexp+sum(1:i));
    time{i} = data(:,2*Nexp+sum(1:Nexp)+sum(1:i)-(i-1):2*Nexp+sum(1:Nexp)+sum(1:i));    
  end
else
   error('Wrong type definition!')
end
