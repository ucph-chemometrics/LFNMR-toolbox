function [data,resi] = ppc(DataA,DataB);
% Principal Phase Correction. Performs phase rotation of 
% quadrature data without knowledge of the phase angle.
%
% I/O: [data,resi] = ppc(DataA,DataB);
%
% DataA and DataB are the two quadrature channels given
% as column vectors.
%
%
% Henrik Toft Pedersen, 14-Jan-2002

if size(DataA,1) < size(DataA,2)
  DataA = DataA';
end
if size(DataB,1) < size(DataB,2)
  DataB = DataB';
end

[U,S,V] = svd([DataA,DataB],0);
Int     = U*S;
data    = Int(:,1)*sign(sum(Int(:,1)));
resi    = Int(:,2)*sign(sum(Int(:,1)));
