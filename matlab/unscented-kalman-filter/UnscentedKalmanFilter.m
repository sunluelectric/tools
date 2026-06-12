classdef UnscentedKalmanFilter < handle
%% UnscentedKalmalFilter defines unscented Kalman Filter for descrete time domain system.
% reference: wan2000unscented
% Nonlinear process and measurement models are supported
% It can be used for state estimation, parameter estimation and dual
% estimation.
properties
    n % number of state
    m % number of measurement
    numW % number of process noise
    numV % number of measurement noise
    hProcess % process model function handle
    hMeasurement % measurement model function handle
    q % process noise covariance
    r % measurement noise covariance

    k % time index

    paramL
    paramLambda
    paramAlpha
    paramBeta
    paramKappa

    xhatk % posteriori state estimate
    pk % posteriori state estimate covariance

    X % augmented state
    P % augmented covariance
    sigmaPoint
    wM % mean weight
    wC % covariance weight
end
methods
    function obj = UnscentedKalmanFilter(n, m, varargin)
        obj.n = n;
        obj.m = m;
        ip = inputParser;
        addParameter(ip, 'numProcessNoise', n);
        addParameter(ip, 'numMeasurementNoise', m);
        parse(ip, varargin{:});
        options = ip.Results;
        obj.numW = options.('numProcessNoise');
        obj.numV = options.('numMeasurementNoise');
        obj.paramL = obj.n + obj.numW + obj.numV;
        obj.paramAlpha = 1e-3;
        obj.paramBeta = 2;
        obj.paramKappa = 0;
        obj.paramLambda = obj.paramAlpha^2*(obj.paramL + obj.paramKappa) - obj.paramL;
    end
    function setProcessModel(obj, hProcess, q)
        obj.hProcess = hProcess;
        obj.q = q;
    end
    function setMeasurementModel(obj, hMeasurement, r)
        obj.hMeasurement = hMeasurement;
        obj.r = r;
    end
    function setInitialState(obj, x0, p0)
        obj.k = 0;
        obj.xhatk = x0;
        obj.pk = p0;
    end
    function [stateEstimate, k] = updateStateEstimate(obj, y)
        obj.calculateAugmentedState();
        obj.calculateSigmaPoint();
        obj.update(y);
        stateEstimate = obj.xhatk;
        k = obj.k;
    end
end
methods(Access=private)
    function calculateAugmentedState(obj)
        obj.X = [obj.xhatk;zeros(obj.numW,1);zeros(obj.numV,1)];
        obj.P = blkdiag(obj.pk, obj.q, obj.r);
    end
    function calculateSigmaPoint(obj)
        obj.sigmaPoint = zeros(length(obj.X), 1+2*obj.paramL);
        obj.sigmaPoint(:,1) = obj.X;
        px = (obj.P + obj.P')/2 + 1e-9*eye(length(obj.X)); % make sure that the augmented covariance is positive definite
        sigmaPointDisplacement = ((obj.paramL+obj.paramLambda)*px)^(1/2);
        sigmaPointDisplacement = real(sigmaPointDisplacement);
        for idx = 1:obj.paramL
            obj.sigmaPoint(:,1+idx) = obj.X + sigmaPointDisplacement(:,idx);
            obj.sigmaPoint(:,1+obj.paramL+idx) = obj.X - sigmaPointDisplacement(:,idx);
        end
        obj.wM = [obj.paramLambda/(obj.paramL+obj.paramLambda),(1/(2*(obj.paramL+obj.paramLambda)))*ones(1,2*obj.paramL)]';
        obj.wC = [obj.paramLambda/(obj.paramL+obj.paramLambda)+1-obj.paramAlpha^2+obj.paramBeta,(1/(2*(obj.paramL+obj.paramLambda)))*ones(1,2*obj.paramL)]';
    end
    function update(obj, y)
        obj.k = obj.k + 1;
        % time update
        numSigma = 1+2*obj.paramL;
        xhatkmSigma = zeros(obj.n, numSigma); % sigma point for priori estimation
        for idx = 1:numSigma
            sigmaState = obj.sigmaPoint(1:obj.n, idx);
            sigmaProcessNoise = obj.sigmaPoint((obj.n+1):(obj.n+obj.numW),idx);
            xhatkmSigma(:,idx) = feval(obj.hProcess, sigmaState, sigmaProcessNoise);
        end
        xhatkm = xhatkmSigma*obj.wM;
        xhatkmSigmaDiff = xhatkmSigma - repmat(xhatkm, [1,numSigma]);
        pkm = xhatkmSigmaDiff*diag(obj.wC)*xhatkmSigmaDiff';
        
        yhatSigma = zeros(obj.m, numSigma);
        for idx = 1:numSigma
            sigmaMeasurementNoise = obj.sigmaPoint((obj.n+obj.numW+1):end,idx);
            yhatSigma(:,idx) = feval(obj.hMeasurement, xhatkmSigma(:,idx),sigmaMeasurementNoise);
        end
        yhat = yhatSigma*obj.wM;
        yhatSigmaDiff = yhatSigma - repmat(yhat, [1,numSigma]);
        py = yhatSigmaDiff*diag(obj.wC)*yhatSigmaDiff';
        crossCov = xhatkmSigmaDiff*diag(obj.wC)*yhatSigmaDiff';
        kGain = crossCov*py^(-1); % kalman gain
        % measurement update
        obj.xhatk = real(xhatkm + kGain*(y-yhat));
        obj.pk = real(pkm - kGain*py*kGain');
    end
end
end