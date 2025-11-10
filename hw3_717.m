%% Part b 
clear 
F=[-1 .5; -.5 -1];
sig=[.2 0;0 .5];

T=100; dt=.05; n=T/dt; sqdt=sqrt(dt);
X=zeros(2,n); X(:,1)=[.5;.5];

% Use Euler-Maruyama to generate a time series.
dW=sqdt*sig*randn(2,n);
for i=1:n-1
    Xi=X(:,i);
    X(:,i+1) = Xi + dt*F*Xi + dW(:,i);
end
%% (b): plot
% Pull out the first and second components of the solution vector.
x1=X(1,:); x2=X(2,:);

t=linspace(0,T,n);
plot(t,x1);
hold on; 
plot(t,x2);
legend('x_1','x_2');
title('Time series');
hold off;

%% part (c) 
g=2*eye(2); F=[-1 .5; -.5 -1];
[mean_prior,r_prior,mean_post,r_post]=Kfilter(X,dt,g,F);
%% part (d)
g=[2 0; 0 0]; F=[-1 .5; -.5 -1];
[mean_prior,r_prior,mean_post,r_post]=Kfilter(X,dt,g,F);
%% part (e)
g=[2 0; 0 0]; F=[-1 .1; -.1 -1];
[mean_prior,r_prior,mean_post,r_post]=Kfilter(X,dt,g,F);
%% Part (c), (d), (e) plots

% These plots compare the prior and posterior means and variances, as well 
%   as the truth against the prior and posterior means.
n_obs = size(X(:,1:5:end),2);
t=linspace(0,T,n); t_obs=linspace(0,T,n_obs);
% prior vs posterior: mean, component 1
figure;
subplot(2,2,1);
plot(t_obs,mean_prior(1,:)); hold on; 
plot(t_obs,mean_post(1,:)); plot(t,x1);
hold off;
title("Prior vs posterior for mean of X_1"); 
legend("prior", "post","truth");
% prior vs posterior: mean, component 2
subplot(2,2,2);
plot(t_obs,mean_prior(2,:)); hold on; 
plot(t_obs,mean_post(2,:)); plot(t,x2);
hold off;
title("Prior vs posterior for mean of X_2");
legend("prior", "post","truth");
% prior vs posterior: variance, component 1
subplot(2,2,3);
r1=squeeze(r_prior(1,1,:));
r2=squeeze(r_post(1,1,:));
plot(t_obs,r1); 
hold on;
plot(t_obs,r2); 
hold off;
legend("prior", "post");
title("Prior vs posterior for variance of X_1");
% prior vs posterior: variance, component 2
subplot(2,2,4);
r1=squeeze(r_prior(2,2,:));
r2=squeeze(r_post(2,2,:));
plot(t_obs,r1); 
hold on;
plot(t_obs,r2); 
hold off;
legend("prior", "post");
title("Prior vs posterior for variance of X_2");

% RMSE between true signal and posterior/prior mean 
E_post=sqrt(mean(X(:,1:5:end)-mean_post,2).^2);
E_prior=sqrt(mean(X(:,1:5:end)-mean_prior,2).^2);
disp(E_prior); disp(E_post);

%% Filter function
function [mean_prior,r_prior,mean_post,r_post]=Kfilter(X,dt,g,F)
    % The truth is given by the vector X. Correct using the observations V.
    % Define V. Incorporate new timestep.
    n_new = size(X(:,1:5:end),2);
    sig0=0.2*randn(2,n_new); 
    V = g*X(:,1:5:end) + sig0;
    
    % Prior mean and variance. At each timestep, r is a 2x2 matrix.
    % Guessing that the first prior and posterior mean is just the initial conditions 
    % And the first variance is 0?
    mean_prior=zeros(2,n_new); r_prior=zeros(2,2,n_new);
    mean_post=zeros(2,n_new); r_post=zeros(2,2,n_new);
    mean_prior(:,1)=X(:,1); mean_post(:,1)=X(:,1);
    
    H=eye(2) + dt.*F;
    % We can compute r and r0 exactly
    r = dt*[.2^2 0; 0 .5^2];
    r0 = .2*.2*eye(2); 
    % Posterior mean and variance
    K = zeros(2,2,n_new); % Kalman gain is a matrix for each timestep. 
    % Not sure what the Kalman gain matrix for t=0 will be. For now, it's a matrix
    % of zeros.
    
    for i=1:n_new-1
        % Prior mean and variance
        mean_prior(:,i+1) = H*mean_post(:,i); 
        r_prior(:,:,i+1) = H*r_post(:,:,i)*H' + r; % Don't need CC since everything is real
        
        % Posterior mean and variance
        K(:,:,i+1) = (r_prior(:,:,i+1)*g') / (r0 + g*r_prior(:,:,i+1)*g');
        mean_post(:,i+1) = (eye(2)-squeeze(K(:,:,i+1))*g)*mean_prior(:,i+1) +...
            squeeze(K(:,:,i+1))*V(:,i+1);
        r_post(:,:,i+1) = (eye(2)-squeeze(K(:,:,i+1))*g)*r_prior(:,:,i+1);
    end
end