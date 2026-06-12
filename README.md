# tools

Reusable scripts for data processing, estimation, and control experiments.

This repository is intended as a small personal toolbox: scripts and classes that
are useful across projects, but do not need to live inside a single application
repository.

## Repository layout

```text
matlab/
  kalman-filter/
    KalmanFilter.m
  huber-kalman-filter/
    HuberKalmanFilter.m
  particle-filter/
    SchonParticleFilter.m
  unscented-kalman-filter/
    UnscentedKalmanFilter.m
    testUkf.m
```

## MATLAB filters

### `KalmanFilter`

Discrete-time linear Kalman filter for LTI systems.

Typical workflow:

```matlab
kf = KalmanFilter();
kf.initialize_object(A, C, G, Q, R, x0, P0);
kf.initialize_state();

for k = 1:N
    [xhat, timeIndex] = kf.update_state(y(:, k));
end
```

If the system matrices and noise covariances are fixed for a known horizon, the
gain and covariance sequence can be precomputed:

```matlab
kf.calculate_info_matrix_offline(N);
kf.initialize_state();
```

### `HuberKalmanFilter`

Robust linear Kalman filter that clips measurement residuals using a Huber-style
threshold. It follows the same lifecycle as `KalmanFilter`, with one extra
`huber_gain` argument:

```matlab
hkf = HuberKalmanFilter();
hkf.initialize_object(A, C, G, Q, R, x0, P0, huberGain);
hkf.initialize_state();

for k = 1:N
    [xhat, timeIndex] = hkf.update_state(y(:, k));
end
```

Use this variant when occasional measurement outliers should have limited
influence on the state update.

### `UnscentedKalmanFilter`

Unscented Kalman filter for nonlinear discrete-time systems. The process and
measurement models are supplied as MATLAB function handles.

```matlab
ukf = UnscentedKalmanFilter(n, m);
ukf.setProcessModel(@processModel, Q);
ukf.setMeasurementModel(@measurementModel, R);
ukf.setInitialState(x0, P0);

for k = 1:N
    [xhat, timeIndex] = ukf.updateStateEstimate(y(:, k));
end
```

The process model must accept `(x, w)` and return the next state. The measurement
model must accept `(x, v)` and return the predicted measurement. See
`matlab/unscented-kalman-filter/testUkf.m` for a complete runnable example.

### `SchonParticleFilter`

Particle filter implementation following Schon-style sequential importance
resampling. System-specific behavior is provided through function handles:

```matlab
pf = SchonParticleFilter();
pf.initialize_object( ...
    numState, ...
    numMeasurement, ...
    @updateProcess, ...
    @generateProcessNoise, ...
    @updateMeasurement, ...
    @evaluateWeight, ...
    @generateInitialState, ...
    numParticle);

pf.import_process_noise_archive(processNoiseArchive);
pf.initialize_state();

for k = 1:N
    [xhat, timeIndex] = pf.update_state(y(:, k));
end
```

`processNoiseArchive` is expected to contain one process-noise sample per
particle and time step, with shape compatible with
`numState x numParticle x N`.

## MATLAB path setup

Add the relevant folder to your MATLAB path before using a class:

```matlab
addpath("matlab/kalman-filter")
```

or add all MATLAB tools recursively:

```matlab
addpath(genpath("matlab"))
```

## Conventions

- Classes are handle classes, so updates mutate the filter object state.
- Most filters use an explicit `initialize_object` / `initialize_state` pattern.
- Measurement inputs are column vectors.
- State estimates are returned as column vectors together with the internal time
  index.

## License

This repository is licensed under the MIT License. See `LICENSE` for details.
