function Error = JKval(VALdata,conc,timex,offset,nexp,fit);
%Error-function used by JackKnife

t = VALdata(:,1);
y = VALdata(:,2:end);

switch fit
  case 1  % T1-fit
  	for i=1:nexp
      A = zeros(length(t),i);
      for j = 1:i
        A(:,j) = 1-2*exp(-t/timex{i}(j));
      end
      z = A*conc{i}';
      Error(i) = norm(z-y);
    end
  case 2 % T2-fit with base line offset
    for i=1:nexp
      A = zeros(length(t),i);
      for j = 1:i
        A(:,j) = exp(-t/timex{i}(j));
      end
      z = A*conc{i}' + offset(i);
      Error(i) = norm(z-y);
    end
  case 3 % T2-fit - entire matrix simultaneously
    for i=1:nexp
      A = zeros(length(t),i);
      for j = 1:i
        A(:,j) = exp(-t/timex{i}(1,j));
      end
      z = A*conc{i}' + offset(:,i);
      Error(:,i) = sqrt(sum((y-z).^2))';
    end
  case 4  % T2-fit without base line offset
    for i=1:nexp
      A = zeros(length(t),i);
      for j = 1:i
        A(:,j) = exp(-t/timex{i}(j));
      end
      z = A*conc{i}';
      Error(i) = norm(z-y);
    end
  case 5 % T2-fit without base line offset - entire matrix simultaneously
    for i=1:nexp
      A = zeros(length(t),i);
      for j = 1:i
        A(:,j) = exp(-t/timex{i}(1,j));
      end
      z = A*conc{i}';
      Error(:,i) = sqrt(sum((y-z).^2))';
    end
  case 6 % T1-fit - entire matrix simultaneously
    for i=1:nexp
      A = zeros(length(t),i);
      for j = 1:i
        A(:,j) = 1-2*exp(-t/timex{i}(1,j));
      end
      z = A*conc{i}';
      Error(:,i) = sqrt(sum((y-z).^2))';
    end
end