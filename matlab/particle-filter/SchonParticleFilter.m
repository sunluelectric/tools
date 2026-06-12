classdef SchonParticleFilter < handle
%% SchonParticleFilter is particle filter realization following [Schon,2010].
    properties
        % Basic information (configured in initialization)
        num_of_state
        num_of_measurement
        handle_update_process
        handle_generate_process_noise
        handle_update_measurement
        handle_evaluate_weight
        num_of_particle
        handle_generate_initial_state

        process_noise_archive

        particle_matrix % a matrix of particle_matrix, (num_of_state, num_of_particle)
        time_index
        state_estimate
    end
    methods
        function obj = SchonParticleFilter()
        end
        function initialize_object(obj,...
                num_of_state,...
                num_of_measurement,...
                handle_update_process,...
                handle_generate_process_noise,...
                handle_update_measurement,...
                handle_evaluate_weight,...
                handle_generate_initial_state,...
                num_of_particle)
            obj.num_of_state = num_of_state;
            obj.num_of_measurement = num_of_measurement;
            obj.handle_update_process = handle_update_process;
            obj.handle_generate_process_noise = handle_generate_process_noise;
            obj.handle_update_measurement = handle_update_measurement;
            obj.handle_evaluate_weight = handle_evaluate_weight;
            obj.handle_generate_initial_state = handle_generate_initial_state;
            obj.num_of_particle = num_of_particle;
        end
        function initialize_state(obj)
            obj.time_index = 0;
            obj.state_estimate = zeros(obj.num_of_state,1);
            obj.particle_matrix = zeros(obj.num_of_state,obj.num_of_particle);
            obj.particle_matrix = obj.particle_matrix + feval(obj.handle_generate_initial_state,obj.num_of_particle);
        end
        function import_process_noise_archive(obj, process_noise_archive)
            obj.process_noise_archive = process_noise_archive;
        end
        function [state_estimate,time_index] = update_state(obj,instant_measurement)
            obj.time_index = obj.time_index + 1;
            obj.particle_matrix = feval(obj.handle_update_process,obj.particle_matrix) + obj.process_noise_archive(:,:,obj.time_index);
            % Calculate importance weights
            particle_residual = repmat(instant_measurement,[1,obj.num_of_particle]) - feval(obj.handle_update_measurement,obj.particle_matrix);
            particle_weight = feval(obj.handle_evaluate_weight, particle_residual);
            particle_weight = particle_weight/sum(particle_weight);
            % Calculate state estimate
            for temp = 1:obj.num_of_state
                obj.state_estimate(temp) = obj.particle_matrix(temp,:)*particle_weight';
            end
            % Resampling
            particle_significance_index = zeros(1, obj.num_of_particle);
            uniform_samples = ((0:obj.num_of_particle - 1)+rand)/obj.num_of_particle;
            particle_matrix_weight_cumsum = cumsum(particle_weight);
            k = 1;
            for temp = 1:obj.num_of_particle
                while (particle_matrix_weight_cumsum(k) < uniform_samples(temp))
                    k = k+1;
                end
                particle_significance_index(temp) = k;
            end
            obj.particle_matrix = obj.particle_matrix(:,particle_significance_index);
            state_estimate = obj.state_estimate;
            time_index = obj.time_index;
        end
    end
end
