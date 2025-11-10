%% Problem 1(a): generate a Markov chain
clear
P=[0 1/3 2/3;
    .5 .5 0;
    .25 .5 .25];
N=1000;
alpha=1/3*ones(1,3);

U=zeros(N,1);
X=zeros(N,1);
for n=1:N
    U(n)=rand(); 
    sum=0;
    j=0;
    while sum<U(n)
        j=j+1;
        if n==1
            sum=sum+alpha(j);
        else
            sum=sum+P(X(n-1),j);
        end
    end
    X(n)=j;
end
%% 1(a) plot
figure;
subplot(1,2,1);
stairs(linspace(1,N,N),X);
axis([0 1000 0.5 3.5]);
title("Markov Chain");

subplot(1,2,2);
stairs(linspace(1,N,N),X);
axis([0 100 0.5 3.5]);
title("Limited Markov Chain");

%% Problem 1(b): solve for pi vector
A=[-1 .5 .25; 
    1/3 -.5 .5; 
    2/3 0 -.75
    1 1 1];
b=[0;0;0;1];
pi=A\b;
disp(pi); disp(pi'*P);

%% 1(c): check consistency
figure;
histogram(X,'Normalization','pdf');
title("Histogram of $$X$$ with $$N=1000$$","Interpreter","latex");

%% Problem 2(b)
clear
% Define the state values
s_st=2.3; s_un=0.3;
% nu is the rate from st to un; mu is the rate from un to st
% Designed to be more likely to stay in "stable" state
nu=.2; mu=1;
E_theory = (mu*s_st+nu*s_un)/(mu+nu)

% Test the expectation as trajectory length grows
n=3;
ex_error=zeros(n,1);
Ts=zeros(n,1);
for k=1:n
    % Simulation end time
    T=10^k; Ts(k)=T;
    
    % Test CDFs of "time-spents"
    T_st=[]; T_un=[];
    
    % Initial state 
    % t_pts stores the times at which the states flip.
    x=[]; t_pts=[]; i=1; t_pts(i)=0; x(i)=s_st;
    % State indicator flag
    sflag=true;
    while t_pts(i)<T
        if x(i)==s_st
            rate=nu;
        else 
            rate=mu; 
        end
        % Sample the time to spend in current state from an exp. distribution
        time_spent=exprnd(1/rate,1,1);
        if sflag
            T_st(end+1)=time_spent;
        else 
            T_un(end+1)=time_spent;
        end
        
        % Flip states, but only before end time
        test_time=t_pts(i)+time_spent;
        if test_time>T
            break
        end
        t_pts(i+1)=test_time;
        if sflag 
            x(i+1)=s_un; sflag=false;
        else 
            x(i+1)=s_st; sflag=true;
        end
        i=i+1;
    end
    
    % Test the expectation. Weight the x-pts by the time spent each state since
    %   the points are unequally spaced.
    wait_times=diff(t_pts);
    % Have to leave off last x point since taking differences
    E_sim = sum(x(1:end-1).*wait_times)/sum(wait_times)
    ex_error(k)=abs(E_sim-E_theory);
end
% Plot expectation error
figure; plot(Ts,ex_error); title("Error reduction");

%% This plot confirms that the model prefers the stable setting.
figure; stairs(t_pts,x); title("Trajectory");

%% 2(b) comparison to theory

% CDFs of switching (waiting) times
% T<=t is an array of binary values for given t. Taking the mean at this
%   given value of t will give a probability.
%   Repeating this for each value of t in t_pts provides a discretized CDF.
tn=7; t_eq=linspace(0,tn,500);
cdf_st=arrayfun(@(t) mean(T_st<=t),t_eq);
cdf_un=arrayfun(@(t) mean(T_un<=t),t_eq);

% CDF comparison: unstable
figure; subplot(1,2,1); plot(t_eq,cdf_un);
hold on; 
plot(t_eq,(1-exp(-mu.*t_eq)));
title("Validation of unstable switching time"); 
legend("Simulation","Theory",Location="northwest");
axis([0 tn 0 1.2]);
hold off;

% CDF comparison: stable
subplot(1,2,2); plot(t_eq,cdf_st);
hold on; 
plot(t_eq,(1-exp(-nu.*t_eq)));
title("Validation of stable switching time"); 
legend("Simulation","Theory",'Location','northwest');
hold off;

%% Problem 3: Plot the mean and variance evolutions
clear
n=25;
t=linspace(0,n,50);

% Mean
x0=0; a=.2; z=-a+2i; f=.4;
mean_x=x0.*exp(z.*t) + f.*(1-exp(z.*t))./(-z);

% Parametric plot
mean_stationary = (f/(-z))*ones(50,1);
plot3(t, real(mean_x), imag(mean_x)); hold on;
plot3(t,real(mean_stationary),imag(mean_stationary));
xlabel("t"); ylabel("Re(<x_t>)"); zlabel("Im(<x_t>)");
legend("Mean","Equilibrium Value");
title("Mean of $$x_t$$",Interpreter="latex");
hold off;

% Variance
sigma=.9; x02=0; 
var_stationary = (sigma^2/(2*z))*ones(50,1);
var_x=x02.*exp(2*z.*t) + (sigma^2/(2*z)).*(1-exp(2*z.*t));
plot3(t, real(var_x), imag(var_x)); hold on;
plot3(t,real(var_stationary),imag(var_stationary));
xlabel("t"); ylabel("Re(Var(X))"); zlabel("Im(Var(X))");
legend("Variance","Equilibrium Value");
title("Variance of $$x_t$$",Interpreter="latex");
hold off;

