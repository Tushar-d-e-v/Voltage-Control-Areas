%%
% Step 1 ---------------------------------------------------------------------------

n_buses = 39; % Total buses
n_gens = 10; % Generator buses

gen_indices = 30:39; % Indices of generator buses

define_constants;

% Load the New England 39-bus system case
mpc = loadcase('case39');

% Compute Y-bus matrix
[Ybus, ~, ~] = makeYbus(mpc.baseMVA, mpc.bus, mpc.branch);

% Ensure Ybus is a full matrix
Ybus = full(Ybus);

% Display Y-bus matrix in complex matrix form
disp('Y-Bus Admittance Matrix (p.u.) - Complex Values:');
disp(Ybus);  % Complex matrix shown in standard MATLAB format

% Run power flow analysis using Newton-Raphson method
results = runpf(mpc);

% Check if the power flow converged
if results.success
    disp('Power Flow Converged Successfully');
    
    % Extract bus voltages (Vm) and angles (Va)
    bus_numbers = results.bus(:, 1);
    voltages = results.bus(:, 8);  % Voltage magnitudes in p.u.
    angles = results.bus(:, 9);    % Voltage angles in degrees

    % Display results
    fprintf('\nBus Voltage Magnitudes and Angles:\n');
    fprintf('-----------------------------------\n');
    fprintf('Bus No.   Voltage (p.u.)   Angle (deg)\n');
    fprintf('-----------------------------------\n');
    for i = 1:length(bus_numbers)
        fprintf('%5d      %8.4f        %8.4f\n', bus_numbers(i), voltages(i), angles(i));
    end
else
    disp('Power Flow Did Not Converge');
end


% Voltage magnitudes and angles
V = results.bus(:, VM);
theta = deg2rad(results.bus(:, VA));

% Compute J21 and J22
J11 = zeros(n_buses, n_buses);
J12 = zeros(n_buses, n_buses);
J21 = zeros(n_buses, n_buses);
J22 = zeros(n_buses, n_buses);

for j = 1:n_buses
    for i= 1:n_buses    
            for k= 1:n_buses
                if k~=i
                    omega=theta(k) - theta(i) + angle(Ybus(i, k));
                    J11(i, k) = J11(i, k) + V(i) * V(k) * abs(Ybus(i, k)) * sin(omega);
                    J12(i, k) = J12(i, k) + V(i) * abs(Ybus(i, k)) * cos(omega);
                    J21(i, k) = J21(i, k) - V(i) * V(k) * abs(Ybus(i, k)) * cos(omega);
                    J22(i, k) = J22(i, k) + V(i) * abs(Ybus(i, k)) * sin(omega);
                else
                end
            end
        J11(i, i) = V(i).^2 .* abs(Ybus(i,i)) .* sin(angle(Ybus(i,i)));
        J12(i, i) = 2 * abs(Ybus(i, i)) * V(i).* cos(angle(Ybus(i,i)));
        J21(i, i) = -(V(i).^2 .* abs(Ybus(i,i)) .* cos(angle(Ybus(i,i))));
        J22(i, i) = 2 * abs(Ybus(i, i)) * V(i).* sin(angle(Ybus(i,i)));
    end
end

% Extract Jg for generator buses
J = [
    J11 J12; 
    J21 J22
    ];
Jg = [J21(gen_indices, :) J22(gen_indices, :)];

S= Jg/J;

S_reduced = S(:, 40:68);

disp('Reduced Sensitivity Matrix S_reduced:');
disp(S_reduced);
sensitivities = abs(S_reduced(:));
max_sensitivity = max(sensitivities);
S_reduced=abs(S_reduced/max_sensitivity);
PQ_indices = setdiff(1:n_buses, gen_indices);

n_gens = length(gen_indices);
figure;
hold on;
colors = lines(n_gens);

for i = 1:n_gens
    plot(PQ_indices, S_reduced(i, :), '-o', 'Color', colors(i,:), 'LineWidth', 2, ...
        'DisplayName', sprintf('Gen Bus %d', gen_indices(i)));
end

xlabel('PQ Bus Number');
ylabel('Normalized Sensitivity');
title('Sensitivity vs PQ Bus for Different Generators');
legend('Location', 'northeastoutside');
grid on;
hold off;

%% Define Sensitivity Ranges (User Defined)
R1 = 0.5;
R2 = 0.3;
R3 = 0.07;
R4 = 0.02;
R5 = 0;

ranges = [1, R1, R2, R3, R4, R5]; 

%% Get Number of Generators and Buses
[n_gens, n_buses] = size(S_reduced); 
bus_indices = 1:n_buses; 
VCA_groups = cell(n_gens, 1);
bus_assignment = zeros(n_buses, 1); 


for r = 1:length(ranges)-1 
    for i = 1:n_gens
        selected_buses = find(S_reduced(i, :) >= ranges(r) & S_reduced(i, :) > ranges(r+1)); % Buses within range
        
        for j = selected_buses
           
            if bus_assignment(j) == 0
                bus_assignment(j) = i;
                VCA_groups{i} = [VCA_groups{i}, j];
            else
                
                VCA_groups{i} = unique([VCA_groups{i}, j]);
            end
        end
    end
end

adjacency_matrix = zeros(n_gens); 
for i = 1:n_gens
    for j = i+1:n_gens
        if ~isempty(intersect(VCA_groups{i}, VCA_groups{j})) 
            adjacency_matrix(i, j) = 1;
            adjacency_matrix(j, i) = 1;
        end
    end
end

VCA_final = cell(n_gens, 1);
VCA_generators = cell(n_gens, 1); 
visited = zeros(n_gens, 1);

for i = 1:n_gens
    if visited(i) == 0
        queue = i;
        merged_group = [];
        merged_gens = [];

        while ~isempty(queue)
            gen = queue(1);
            queue(1) = []; 
            
            if visited(gen) == 1
                continue;
            end
            
            visited(gen) = 1;
            merged_group = [merged_group, VCA_groups{gen}]; 
            merged_gens = [merged_gens, gen]; 
            neighbors = find(adjacency_matrix(gen, :) == 1);
            queue = [queue, neighbors]; 
        end
        
        VCA_final{i} = unique(merged_group);
        VCA_generators{i} = unique(merged_gens);
    end
end

disp('Final Voltage Control Areas (VCAs) with Contributing Generators:');
for i = 1:n_gens
    if ~isempty(VCA_final{i})
        fprintf('VCA %d (Generators: ', i);
        fprintf('%d ', VCA_generators{i} + 29);
        fprintf(') -> Buses: ');
        fprintf('%d ', VCA_final{i});
        fprintf('\n');
    end
end



