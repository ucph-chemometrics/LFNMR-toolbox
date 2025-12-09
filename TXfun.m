function err = TXfun(TX);

global fplot fstr Plothandle t y 

switch fstr
  case 'T1fun'
    % T1fun Used by EXPRELAX.
    %
    %	T1fun(T1) returns the least squares error between the 
    % relaxation data and the function values computed by 
    % the current parameters in T1.
    %	The T1 relaxation is described as
    %
    %	  y =  c(1)*(1-2*exp(-t/T1(1))) + ... + c(n)*(1-2*exp(-t/T1(n)))
    %
    %	with n linear parameters and n nonlinear parameters.

    A = zeros(length(t),length(TX));
    for j = 1:length(TX)
      A(:,j) = 1-2*exp(-t/TX(j));
    end
    c = A\y;
    z = A*c;

    if (fplot > 0)
      set(Plothandle,'ydata',z);
      drawnow;
    end;

    err = norm(z-y);
    
  case 'T2fun'
    % T2fun used by EXPRELAX.
    %
    %	T2fun(T2) returns the least squares error between the 
    % relaxation data and the function values computed by 
    % the current parameters in T2.
    %	The T2 relaxation is described as
    %
    %	  y =  c(1)*exp(-t/T2(1)) + ... + c(n)*exp(-t/T2(n)) + c(n+1)
    %
    %	with n+1 linear parameters (including offset) and n nonlinear parameters.

    A = zeros(length(t),length(TX));
    for j = 1:length(TX)
      A(:,j) = exp(-t/TX(j));
    end;
    A(:,length(TX)+1) = 1.0;
    c = A\y;
    z = A*c;

    if (fplot > 0)
      set(Plothandle,'ydata',z);
      drawnow;
    end;

    err = norm(z-y);	% NORM(V) = norm(V,2) => NORM(V,P) = sum(abs(V).^P)^(1/P)

  case 'T2funM'
    % T2funM used by EXPRELAX.
    %	T2funM(T2) returns the least squares error between the 
    % entire relaxation data matrix and the function values  
    % computed by the current parameters in T2.
    %	The T2 relaxation is described as
    %
    %	  y =  c(1)*exp(-t/T2(1)) + ... + c(n)*exp(-t/T2(n))
    %
    %	with n linear parameters and n nonlinear parameters.

    A = zeros(length(t),length(TX));
    for j = 1:length(TX)
      A(:,j) = exp(-t/TX(j));
    end;

    A(:,length(TX)+1) = 1.0;
    c = A\y;
    z = A*c;

    z1 = mean(z');
    if (fplot > 0)
      set(Plothandle,'ydata',z1);
      drawnow;
    end;

    err = norm(z-y,'fro');	% NORM(V) = norm(V,2) => NORM(V,P) = sum(abs(V).^P)^(1/P)

  case 'T2funNB'
    % T2funNB used by EXPRELAX.
    %
    %	T2funNB(T2) returns the least squares error between the 
    % relaxation data and the function values computed by 
    % the current parameters in T2 not including offset.
    %	The T2 relaxation is described as
    %
    %	  y =  c(1)*exp(-t/T2(1)) + ... + c(n)*exp(-t/T2(n))
    %
    %	with n linear parameters (excluding offset) and n nonlinear parameters.

    A = zeros(length(t),length(TX));
    for j = 1:length(TX)
      A(:,j) = exp(-t/TX(j));
    end;
    c = A\y;
    z = A*c;

    if (fplot > 0)
      set(Plothandle,'ydata',z);
      drawnow;
    end;

    err = norm(z-y);	% NORM(V) = norm(V,2) => NORM(V,P) = sum(abs(V).^P)^(1/P)
    
  case 'T2funMNB'
    % T2funMNB used by EXPRELAX.
    %	T2funMNB(T2) returns the least squares error between the 
    % entire relaxation data matrix and the function values  
    % computed by the current parameters in T2.
    %	The T2 relaxation is described as
    %
    %	  y =  c(1)*exp(-t/T2(1)) + ... + c(n)*exp(-t/T2(n))
    %
    %	with n linear parameters and n nonlinear parameters.

    A = zeros(length(t),length(TX));
    for j = 1:length(TX)
      A(:,j) = exp(-t/TX(j));
    end;

    c = A\y;
    z = A*c;

    z1 = mean(z');
    if (fplot > 0)
      set(Plothandle,'ydata',z1);
      drawnow;
    end;

    err = norm(z-y,'fro');	% NORM(V) = norm(V,2) => NORM(V,P) = sum(abs(V).^P)^(1/P)
    
  case 'T1funM'
    % T1funM used by EXPRELAX.
    %	T1funM(T1) returns the least squares error between the 
    % entire relaxation data matrix and the function values  
    % computed by the current parameters in T1.
    %	The T1 relaxation is described as
    %
    %	  y =  c(1)*(1-2*exp(-t/T1(1))) + ... + c(n)*(1-2*exp(-t/T1(n)))
    %
    %	with n linear parameters and n nonlinear parameters.

    A = zeros(length(t),length(TX));
    for j = 1:length(TX)
      A(:,j) = (1-2*exp(-t/TX(j)));
    end;

    c = A\y;
    z = A*c;

    z1 = mean(z');
    if (fplot > 0)
      set(Plothandle,'ydata',z1);
      drawnow;
    end;

    err = norm(z-y,'fro');	% NORM(V) = norm(V,2) => NORM(V,P) = sum(abs(V).^P)^(1/P)
    
end;