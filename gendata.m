function data=gendata(type,Samples,time,M1,M2,Tx,corr,Noise,init);
% Generates a data set with exponential decay profiles
%
% I/O: data=gendata(type,samples,time,M1,M2,Tx,corr,noise,init);
%
% type = 1   inversion recovery data
% type = 2   CPMG data
% samples    number of samples to genereate in set
% time       the time axis to be used
% M1/M2      Lower (M1) and upper (M2) limits of contents for the specified components
% Tx         vector of time constants to be used
% corr       correlation coefficient of the different components
% noise      specifies a noise level in percent
% init       optional - 'state' (seed) to use in the randon generator (for noise)
%
% Example:   data=gendata(2,30,[1:4:2000],[30,25,30],[40,40,35],[50,150,450],0.3,0.1,100);
%
% Henrik Toft Pedersen & Rasmus Bro, 29-May-2000

Nexp=length(M1);
Points=length(time);
data=zeros(Samples,Points);
if size(time,1)>size(time,2)
  time=time';
end

if (nargin == 9) & ~isempty(init)
  randn('state',init);		% seeding randn-generator for reproducibility
end

M=zeros(Samples,Nexp);
Phi=eye(Nexp);
Phi(find(~Phi))=corr;
M=orth(randn(Samples,Nexp))*chol(Phi);

% Scale data to span the right min/max
for j = 1:Nexp
   M(:,j)=(M(:,j)/(max(M(:,j))-min(M(:,j))))*(max([M2(j);M1(j)])-min([M2(j);M1(j)]));
   M(:,j) = M(:,j) - min(M(:,j)) + min([M2(j);M1(j)]);
   
  if type==1
  	data=data+M(:,j)*(1-2*exp(-time/Tx(j)));
  elseif type==2
    data=data+M(:,j)*exp(-time/Tx(j));
  end

end
  

%%%%%%%%% NOISE %%%%%%%%%
E=randn(size(data));
dsize=norm(data,'fro');
Esize=norm(E,'fro');
E=(E/Esize)*dsize;
data=data+E*Noise*0.01;
%%%%%%%%%%%%%%%%%%%%%%%%%

%for i=1:Samples
%	if min(data(i,:))<0 % only positive values
%		data(i,:)=data(i,:)-min(data(i,:));
%	end
    
%	OffSet=0.01*B*data(i,1);     % Er det rigtig at gøre dette individuelt for hver prøve?
%  data(i,:)=data(i,:)+OffSet;  % Eller skal man estimere ét niveau og så give alle det?
%end