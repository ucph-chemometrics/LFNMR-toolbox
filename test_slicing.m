load slicing_test;

fprintf('\nTesting slicing algorithm on a 5 component system:');
fprintf('\n[20 40 80 160 320]\n');

NoComp = 5;
count=0;
t1s=0;
t2s=0;
t3s=0;
t4s=0;
t0=clock;

% Matrix fit
fprintf('\nAs reference we perform a MatrixFit:\n');t1=clock;
TX=expfit(5,data,time,NoComp,0);
fprintf('\nMatrixFit:\n');
fprintf('Characteristic relaxation times:\n');
fprintf(' %10.4f',TX.time{NoComp}(1,:));
fprintf('\n\n');
% Model Error (SSE)
t1s=t1s+etime(clock,t1);
   
% DECRA
t2=clock;
Model = slicing(data,time,NoComp,2,1);
%T(i,:) = Model.T2(:,4)';
t2s=t2s+etime(clock,t2);
   
% Slicing[1 10 100]
t3=clock;
Model = slicing(data,time,NoComp,3,[1 10 100]);
%T(i,:) = Model.T2(:,4)';
t3s=t3s+etime(clock,t3);

% PowerSlicing
t4=clock;
Model = slicing(data,time,NoComp);
%T(i,:) = Model.T2(:,4)';
t4s=t4s+etime(clock,t4);
   
disp(['Elapsed time (MatrixFit)           = ',num2str(t1s)])
disp(['Elapsed time (DECRA)               = ',num2str(t2s)])
disp(['Elapsed time (Slicing[1 10 100])   = ',num2str(t3s)])
disp(['Elapsed time (PowerSlicing)        = ',num2str(t4s)])
disp(['Elapsed time in total              = ',num2str(etime(clock,t0))])

