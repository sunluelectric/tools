classdef KalmanFilter < handle
%% KalmanFilter defines the Kalman filter for discrete LTI system.
    properties
        process_matrix
        measurement_matrix
        process_noise_matrix
        process_noise_covariance
        measurement_noise_covariance
        measurement_noise_info_matrix
        initial_state_priori_estimate
        initial_state_priori_covariance
        num_of_state
        num_of_measurement
        
        time_scale
        is_info_matrix_offline
        
        time_index
        priori_estimate_covariance
        posteriori_estimate_covariance
        kalman_gain
        priori_estimate
        posteriori_estimate
    end
    methods
        function obj = KalmanFilter()
        end
        function initialize_object(obj,...
                process_matrix,...
                measurement_matrix,...
                process_noise_matrix,...
                process_noise_covariance,...
                measurement_noise_covariance,...
                initial_state_priori_estimate,...
                initial_state_priori_covariance)
            obj.process_matrix = process_matrix;
            obj.measurement_matrix = measurement_matrix;
            obj.process_noise_matrix = process_noise_matrix;
            obj.process_noise_covariance = process_noise_covariance;
            obj.measurement_noise_covariance = measurement_noise_covariance;
            obj.initial_state_priori_estimate = initial_state_priori_estimate;
            obj.initial_state_priori_covariance = initial_state_priori_covariance;
            obj.is_info_matrix_offline = false;
            [obj.num_of_measurement,obj.num_of_state] = size(obj.measurement_matrix);
            obj.measurement_noise_info_matrix = obj.measurement_noise_covariance^(-1);
        end
        function calculate_info_matrix_offline(obj,time_scale)
            obj.time_scale = time_scale;
            obj.priori_estimate_covariance = zeros(obj.num_of_state,obj.num_of_state,obj.time_scale);
            obj.posteriori_estimate_covariance = zeros(obj.num_of_state,obj.num_of_state,obj.time_scale);
            obj.kalman_gain = zeros(obj.num_of_state,obj.num_of_measurement,obj.time_scale);
            
            obj.priori_estimate_covariance(:,:,1) = obj.initial_state_priori_covariance;
            for iter_item = 1:obj.time_scale
                obj.posteriori_estimate_covariance(:,:,iter_item) = (obj.priori_estimate_covariance(:,:,iter_item)^(-1) + obj.measurement_matrix'*obj.measurement_noise_info_matrix*obj.measurement_matrix)^(-1);
                obj.kalman_gain(:,:,iter_item) = obj.posteriori_estimate_covariance(:,:,iter_item)* obj.measurement_matrix'*obj.measurement_noise_info_matrix;
                if (iter_item ~= obj.time_scale)
                    obj.priori_estimate_covariance(:,:,iter_item+1) = obj.process_matrix*obj.posteriori_estimate_covariance(:,:,iter_item)*obj.process_matrix' + obj.process_noise_matrix*obj.process_noise_covariance*obj.process_noise_matrix';
                end
            end
            obj.is_info_matrix_offline = true;
        end
        function initialize_state(obj)
            obj.time_index = 0;
            obj.priori_estimate = obj.initial_state_priori_estimate;
            obj.posteriori_estimate = zeros(obj.num_of_state,1);
            if obj.is_info_matrix_offline
            else
                obj.priori_estimate_covariance = obj.initial_state_priori_covariance;
                obj.priori_estimate_covariance = zeros(obj.num_of_state,obj.num_of_state);
                obj.kalman_gain = zeros(obj.num_of_state,obj.num_of_measurement);
            end
        end
        function [state_estimate,time_index] = update_state(obj,instant_measurement)
            obj.time_index = obj.time_index + 1;
            if obj.is_info_matrix_offline
                obj.posteriori_estimate = obj.priori_estimate + obj.kalman_gain(:,:,obj.time_index)*(instant_measurement - obj.measurement_matrix*obj.priori_estimate);
                obj.priori_estimate = obj.process_matrix*obj.posteriori_estimate;
            else
                obj.posteriori_estimate_covariance = (obj.priori_estimate_covariance^(-1) + obj.measurement_matrix'*obj.measurement_noise_info_matrix*obj.measurement_matrix)^(-1);
                obj.kalman_gain = obj.posteriori_estimate_covariance* obj.measurement_matrix'*obj.measurement_noise_info_matrix;
                obj.posteriori_estimate = obj.priori_estimate + obj.kalman_gain*(instant_measurement - obj.measurement_matrix*obj.priori_estimate);
                obj.priori_estimate = obj.process_matrix*obj.posteriori_estimate;
                obj.priori_estimate_covariance = obj.process_matrix*obj.posteriori_estimate_covariance*obj.process_matrix' + obj.process_noise_matrix*obj.process_noise_covariance*obj.process_noise_matrix';
            end
            state_estimate = obj.posteriori_estimate;
            time_index = obj.time_index;
        end
    end
end
