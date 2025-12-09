function TXdata=jackknife(fit,data,time,nexp,method,nsegmin,nsegmax,nplot);
%Version 2.0
%
%Exponential fitting of relaxation data, including a sorting of the 
%calculated parameters according to the size of the time constants.
%
%TXexpJK = jackknife(fit,data,time,Nexp,method,NsegMin,NsegMax);
%
%  fit = 1    T1-fit (for fitting Inversion Recovery data)
%  fit = 2    T2-fit (for fitting CPMG and FID relaxation data)
%  fit = 3    T2-fit on the entire matrix (with baseline offset)
%  fit = 4    T2-fit without baseline offset correction
%  fit = 5    T2-fit on the entire matrix (without baseline offset)
%  fit = 6    T1-fit on the entire matrix
%
%  data       relaxation data arranged with samples in rows
%  time       the corresponding time axis for the relaxation data
%
%  Nexp       number of exponentials to fit
%
%  method = 1 segmented cross validation by "111222333" scheme
%  method = 2 segmented cross validation by "123123123" scheme
%
%  NsegMin    min number of validation segments
%  NsegMax    max number of validation segments
%
%An example:
%T2expJK = jackknife(2,data,time,3,1,2,10);
%
%
%Henrik Toft Pedersen, KVL/LMT, 11-Jan-2002
%
%USES: EXPRELAX, TXFUN, JKVAL

% Fitting of data
more off
clear global

[row,coloumn]=size(time);
if coloumn>row
  time=time';
end;
[row,coloumn]=size(data);
if coloumn==1
  data=data';
end
  
% Global variables
clear global
global Snumber;
global MAXSnumber;


if (fit==1) | (fit==2) | (fit==4)
  %%%%%%%%%%%%%%%%%%%%%%%% START fit = 1,2 and 4 %%%%%%%%%%%%%%%%%%%%%%%%%%%%
  TXdata.Method   = method;
  TXdata.NsegMin  = nsegmin;
  TXdata.NsegMax  = nsegmax;
  TXdata.val      = [];

  [MAXSnumber,DataPoints]=size(data);

  nseg=nsegmax-nsegmin+1;
  for Snumber=1:MAXSnumber
    for Segment=nsegmin:nsegmax			% Relaxation curve divided in validation segments
      SegmentSize=floor(DataPoints/Segment);
      ErrorExp=zeros(1,nexp);
      for Interval=1:Segment
		    disp(['Sample number: ', int2str(Snumber), ' of ' int2str(MAXSnumber)]);
        disp(['[Segment,Interval] = [',num2str(Segment),' # ',num2str(nsegmax),' ; ',num2str(Interval),' # ',num2str(Segment),']']);
        disp(char(10))
        if method==1
          % Calculation of Calibration and Validation data
          CalibrationData=data(Snumber,:);
          CalibrationTime=time;
          if (Interval~=Segment)
            ValidationData=CalibrationData((Interval-1)*SegmentSize+1:Interval*SegmentSize);
            ValidationTime=CalibrationTime((Interval-1)*SegmentSize+1:Interval*SegmentSize);
            CalibrationData((Interval-1)*SegmentSize+1:Interval*SegmentSize)=[];
            CalibrationTime((Interval-1)*SegmentSize+1:Interval*SegmentSize)=[];
          elseif (Interval==Segment) & (Segment>1)
            ValidationData=CalibrationData((Interval-1)*SegmentSize+1:DataPoints);
            ValidationTime=CalibrationTime((Interval-1)*SegmentSize+1:DataPoints);
            CalibrationData((Interval-1)*SegmentSize+1:DataPoints)=[];
            CalibrationTime((Interval-1)*SegmentSize+1:DataPoints)=[];
          end
        elseif method==2
          % Calculation of Calibration and Validation data
          CalibrationData=data(Snumber,:);
          CalibrationTime=time;
          if (Segment>1)
            ValidationData=data(Snumber,Interval:Segment:DataPoints);
            ValidationTime=time(Interval:Segment:DataPoints);
            CalibrationData(Interval:Segment:DataPoints)=[];
            CalibrationTime(Interval:Segment:DataPoints)=[];
          end
        end      
        % Calibration
        CALdata=[CalibrationTime,CalibrationData'];
        [conc,timex,residual,offset] = exprelax(fit,CALdata,nexp,0);
        [conc,timex,offset,resi] = splitfit(fit,[residual,offset,conc,timex]);
        for i=1:nexp
          [newtime,newconc]		= sortfit(timex{i},conc{i});
          conc{i} = newconc;
          timex{i} = newtime;
        end
        % Validation
        if Segment==1
          ErrorVector=residual;
        else
          VALdata = [ValidationTime,ValidationData'];
          ErrorVector=JKval(VALdata,conc,timex,offset,nexp,fit);
        end
        ErrorExp=ErrorExp+ErrorVector.^2;
        TXdata.conc(Snumber).segments(Segment).intervals(Interval).factors = conc;
        TXdata.time(Snumber).segments(Segment).intervals(Interval).factors = timex;
      end;
      TXdata.val(Snumber).segments(Segment).factors = ErrorExp.^(1/2);
    end
  end

  %%%%%%%%%%%%%%%%%%%%%%%% END fit = 1,2 and 4 %%%%%%%%%%%%%%%%%%%%%%%%%%%%
  
elseif (fit==3) | (fit==5) | (fit==6)
  %%%%%%%%%%%%%%%%%%%%%%%% START fit = 3,5 and 6 %%%%%%%%%%%%%%%%%%%%%%%%%%%%
  TXdata.Method   = method;
  TXdata.NsegMin  = nsegmin;
  TXdata.NsegMax  = nsegmax;
  TXdata.val      = [];
  
  [MAXSnumber,DataPoints]=size(data);
  
  nseg=nsegmax-nsegmin+1;
	for Segment=nsegmin:nsegmax			% Relaxation curve divided in validation segments
    SegmentSize=floor(DataPoints/Segment);
    ErrorExp=zeros(MAXSnumber,nexp);
    for Interval=1:Segment
      disp(['[Segment,Interval] = [',num2str(Segment),'#',num2str(nsegmax),'; ',num2str(Interval),'#',num2str(Segment),']']);
			if method==1
	      % Calculation of Calibration and Validation data
        CalibrationData=data;
        CalibrationTime=time;
        if (Interval~=Segment)
					ValidationData=CalibrationData(:,(Interval-1)*SegmentSize+1:Interval*SegmentSize);
        	ValidationTime=CalibrationTime((Interval-1)*SegmentSize+1:Interval*SegmentSize);
	        CalibrationData(:,(Interval-1)*SegmentSize+1:Interval*SegmentSize)=[];
          CalibrationTime((Interval-1)*SegmentSize+1:Interval*SegmentSize)=[];
        elseif (Interval==Segment) & (Segment>1)
					ValidationData=CalibrationData(:,(Interval-1)*SegmentSize+1:DataPoints);
          ValidationTime=CalibrationTime((Interval-1)*SegmentSize+1:DataPoints);
	        CalibrationData(:,(Interval-1)*SegmentSize+1:DataPoints)=[];
          CalibrationTime((Interval-1)*SegmentSize+1:DataPoints)=[];
        end
      elseif method==2
	      % Calculation of Calibration and Validation data
        CalibrationData=data(Snumber,:);
        CalibrationTime=time;
        if (Segment>1)
	        ValidationData=data(:,Interval:Segment:DataPoints);
  	      ValidationTime=time(Interval:Segment:DataPoints);
        	CalibrationData(:,Interval:Segment:DataPoints)=[];
          CalibrationTime(Interval:Segment:DataPoints)=[];
        end
			end      
      % Calibration
      CALdata=[CalibrationTime,CalibrationData'];
      [conc,timex,residual,offset] = exprelax(fit,CALdata,nexp,0);
      timex = ones(MAXSnumber,sum(1:nexp))*diag(timex);
      [conc,timex,offset,resi] = splitfit(fit,[residual,offset,conc,timex]);
      for i=1:nexp
        [newtime,newconc]		= sortfit(timex{i},conc{i});
        conc{i}  = newconc;
        timex{i} = newtime;
      end
			% Validation
      if Segment==1
        ErrorVector=residual;
      else
		    VALdata = [ValidationTime,ValidationData'];
        ErrorVector=JKval(VALdata,conc,timex,offset,nexp,fit);
      end
      ErrorExp=ErrorExp+ErrorVector.^2;
      TXdata.conc.segments(Segment).intervals(Interval).factors = conc;
      TXdata.time.segments(Segment).intervals(Interval).factors = timex;
		end
    TXdata.val.segments(Segment).factors = ErrorExp.^(1/2);
  end
end %%%%%%%%%%%%%%%%%%%%%%%% END fit = 3,5 and 6 %%%%%%%%%%%%%%%%%%%%%%%%%%%%

%figure
%plot(mean(squeeze(mean(ValCube))'))
%title('Mean over samples (and segments):')
%xlabel('Number of exponentials')
%ylabel('Error')

clear global Snumber;
clear global DataPoints;
disp('Program terminated successfully!');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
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

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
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
