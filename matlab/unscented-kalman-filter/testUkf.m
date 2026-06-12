x0 = [2*pi;0];
p0 = diag([0.1^2;0.1^2]);
q = diag([0.1^2;0.1^2]);
r = diag([0.1^2;0.1^2;0.1^2]);
n = 2;
m = 3;
N = 20;

x = zeros(n,N);
y = zeros(m,N);
for idx = 1:N
    if (idx == 1)
        x(:,idx) = x0 + normrnd(0,sqrt(diag(p0)),[n,1]);
    else
        x(:,idx) = processModel(x(:,idx-1),normrnd(0,sqrt(diag(q)),[n,1]));
    end
    y(:,idx) = measurementModel(x(:,idx), normrnd(0,sqrt(diag(r)),[m,1]));
end

xhat = zeros(n,N);
ukf = UnscentedKalmanFilter(n,m);
ukf.setProcessModel(@processModel,q);
ukf.setMeasurementModel(@measurementModel,r);
ukf.setInitialState(x0,p0);
for idx = 1:N
    [xhatInstant,~] = ukf.updateStateEstimate(y(:,idx));
    xhat(:,idx) = xhatInstant;
end

figure;
for idx = 1:n
    subplot(n,1,idx);
    hold on;
    plot(1:N,x(idx,:),'k-')
    plot(1:N,xhat(idx,:),'r--x')
    xlabel('$k$', 'Interpreter','latex')
    ylabel(sprintf('$x_%d$',idx),'Interpreter','latex');
    legend('True', 'UKF');
    grid on;
end


function xn = processModel(x,w)
    xn = zeros(2,1);
    xn(1) = 0.8*x(1)+0.1*x(2)+w(1);
    xn(2) = sin(x(1))+w(2);
end

function y = measurementModel(x,v)
    y = zeros(3,1);
    y(1) = x(1) + v(1);
    y(2) = x(2) + v(2);
    y(3) = cos(x(1)) + v(3);
end
