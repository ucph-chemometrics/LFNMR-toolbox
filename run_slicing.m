clear 
NoComp = 4;
noise = 0.1;

M1 = (rand(1,NoComp)+1)*20;
M2 = (rand(1,NoComp)+1)*20;


Tx = [20 40 80 160];
Corr = .3;
Type = 5;
time = [1:1:2048];
NumRep = 1000;
count=0;
t1s=0;
t2s=0;
t3s=0;
t4s=0;
t5s=0;

for i=1:NumRep
   t0=clock;
   i
   data=gendata(2,30,time,M1,M2,Tx,Corr,noise);
   
   % Matrix fit
   t1=clock;
   TX=expfit(Type,data,time,NoComp,0);
   T(i,:) = TX.time{NoComp}(1,:)
   t1s=t1s+etime(clock,t1);
   
   % DECRA
   t2=clock;
   Model = slicing(data,time,NoComp,2,1);
   TT(i,:) = Model.T2(:,4)';
   t2s=t2s+etime(clock,t2);
   
   % Slicing[1 10 100]
   t3=clock;
   Model = slicing(data,time,NoComp,3,[1 10 100]);
   TTT(i,:) = Model.T2(:,4)';
   t3s=t3s+etime(clock,t3);

   % Slicing-Bin
   t4=clock;
   Model = slicing(data,time,NoComp,11,[2^0 2^1 2^2 2^3 2^4 2^5 2^6 2^7 2^8 2^9 2^10]);
   TTTT(i,:) = Model.T2(:,4)';
   t4s=t4s+etime(clock,t4);
   
   % PowerSlicing
   t5=clock;
   Model = slicing(data,time,NoComp);
   TTTTT(i,:) = Model.T2(:,4)';
   t5s=t5s+etime(clock,t5);

   disp(['Elapsed time = ',num2str(etime(clock,t0))])
end

disp(['Elapsed time (MatrixFit)           = ',num2str(t1s/NumRep)])
disp(['Elapsed time (DECRA)               = ',num2str(t2s/NumRep)])
disp(['Elapsed time (Slicing[1 10 100])   = ',num2str(t3s/NumRep)])
disp(['Elapsed time (SlicingBin)          = ',num2str(t4s/NumRep)])
disp(['Elapsed time (PowerSlicing)        = ',num2str(t5s/NumRep)])
disp(['Elapsed time in total              = ',num2str(etime(clock,t0))])

figure
ax = [0 200 0 300]

subplot(5,1,1)
i = find(sum(T')<1000);
[n,x]=hist(T(i,:),500);
bar(x,n,5);
axis(ax)
ylabel('Matrix Fit');

subplot(5,1,2)
i = find(sum(TT')<1000);
[n,x]=hist(TT(i,:),500);
bar(x,n,5);
axis(ax)
ylabel('DECRA');

subplot(5,1,3)
i = find(sum(TTT')<1000);
[n,x]=hist(TTT(i,:),500);
bar(x,n,5);
axis(ax)
ylabel('Slicing[1 10 100]');

subplot(5,1,4)
i = find(sum(TTTT')<1000);
[n,x]=hist(TTTT(i,:),500);
bar(x,n,5);
axis(ax)
ylabel('SlicingBin');

subplot(5,1,5)
i = find(sum(TTTTT')<1000);
[n,x]=hist(TTTTT(i,:),500);
bar(x,n,5);
axis(ax)
ylabel('PowerSlicing');
