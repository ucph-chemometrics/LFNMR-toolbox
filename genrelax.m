function relax=genrelax(type);
%
% I/O: relax=genrelax(type);
%
% type = 1    exponential relaxation
% type = 2    gaussian relaxation
% 
% Gives the user the possibility to generate a exponential decay
% based either on a sum of mono-exponential expressions (type=1)
% or a sum of mono-gaussians(type=2).
% 
% Henrik Toft Pedersen, 27.01.2000

disp('  ');

components=[];
while (isempty(components)==1)
	components=input('How many components do you want to use: ');
end

disp('  ');
tp=[];
while (isempty(tp)==1)
	tp=input('How many time points do you want to use: ');
end
disp('  ');
tau=[];
while (isempty(tau)==1)
	tau=input('Enter distance between time points (us): ');
end
disp('  ');
noise=[];
while (isempty(noise)==1)
	noise=input('Enter noise leven (%): ');
end
disp('  ');

time=[4*tau:4*tau:(4*tau*tp)]'/1e6; % only even echo points are generated

if type==1
	amp=[];
	while (isempty(amp)==1)
		amp=input('Enter signal amplitude of summed expression: ');
	end
  disp('  ');
  noise=amp*(noise/100)*rand(tp,1);
  expdata=zeros(length(time),1);
	for j=1:components
   	conctime=[];
		while (isempty(conctime)==1)
			conctime=input(['Enter pairs of amplitudes (%) and time constants (ms) [M0,T2] (#',num2str(j),'): ']);
		end
		M0=amp*conctime(1)/100;
		T2=conctime(2)/1000;
    M=M0*exp(-time/T2);
  	expdata=expdata+M;
  end
  relax=[expdata+noise,time];
  
elseif type==2
	gaussdata=zeros(length(time),1);
	for j=1:components
    
    hight=[];
		while (isempty(hight)==1)
			hight=input(['Enter peak hight (%) (#',num2str(j),'): ']);
    end
    
    center=[];
		while (isempty(center)==1)
			center=input(['Enter time constant (ms) for peak center (#',num2str(j),'): ']);
    end
    center=center/1000;
    
    dist=[];
		while (isempty(dist)==1)
			dist=input(['Enter distance from centre to 2% of full peak hight (ms) (#',num2str(j),'): ']);
		end
    disp('  ');
    dist=dist/1000;
    
    G = hight*exp(-((time-center)/(dist/2)).^2);
   	gaussdata=gaussdata+G;
  end
  plot(time,gaussdata)
  
  gaussexp=zeros(length(time),1); 
	for i=1:length(gaussdata)				% gaussexp=sum((exp((-time)*(1./time)')*diag(gaussdata)')';
   	M=gaussdata(i)*exp(-time/time(i));
    gaussexp=gaussexp+M;
  end
  noise=max(gaussexp)*(noise/100)*rand(tp,1);
  relax=[gaussexp+noise,time];
end
