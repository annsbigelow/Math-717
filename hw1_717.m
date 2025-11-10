%% Problem 1 %%
clear 

% Generate N random numbers from the specified Gaussian 

% Define mean and covariance
mu = [0; 0];
R = [1 0.5; 0.5 1];

figure;
% Increment number of samples N
for i = 1:3
    N = 10^(i+2); 
    p_approx = 0;
    X = 0; 
    k = 1; 
    % Use Matlab's mvrnd
    x = mvnrnd(mu, R, N);
    x1 = x(:,1); x2 = x(:,2);
    for j=1:N
        if (0.9 < x2(j)) && (x2(j) < 1.1)
            X(k) = x1(j);
            k = k + 1;
        end
    end

    subplot(2,2,i);
    histogram(X,'Normalization','pdf');
    title_txt = ['Approximate $$p(x_1|x_2=1)$$ for $$N=$$', num2str(N)];
    title(title_txt,"Interpreter","latex")

    % Compute the confidence interval for each N
    Xn=mean(X);
    sn2 = var(X); sn = sqrt(sn2);
    zc = 1.96; fac = sn/sqrt(N);
    disp_txt = sprintf('confidence interval for N=%d is (%.4f, %.4f).', ...
                   N, Xn - zc*fac, Xn + zc*fac);
    disp(disp_txt);
    disp(['mean = ', num2str(Xn), ' variance = ', num2str(sn2)]);
end

%% Problem 3 %%
clear

% Calculate the inner integral using Monte Carlo (Method 1 from Lecture)
fac = 1;
i=1;
while fac > 0.05
    N = 10^i;
    U1 = 2*rand(1,N);
    U2 = rand(1,N);
    I = 2*mean(exp(U2).*U1.^U2); 

    % Calculate variance 
    sn2 = sum((exp(U2).*U1.^U2 - 0.5*I).^2)/(N-1);
    %sn2 = var(exp(U2).*mean(U1.^U2));
    
    sn = sqrt(sn2);
    fac = 1.96*sn/sqrt(N);
    disp_txt = sprintf('N=%d, Integral approximation = %.4f, Sample mean = %.4f, Sample variance = %.4f, alpha = %.4f', N,I,I/2,sn2, fac);
    disp(disp_txt);

    i = i+1;
end
