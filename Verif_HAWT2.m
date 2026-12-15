
clc;
clear;
close all;

%% ========================================================
% SIMULASI PENGARUH JUMLAH BILAH TERHADAP KECEPATAN SUDUT
% Horizontal Axis Wind Turbine (HAWT)
%
% Variasi bilah : 3, 4, dan 6
% Kecepatan angin: 5 m/s
% Durasi         : 60 s
% Time step      : 0.01 s
% Solver         : ode45
%% ========================================================


%% 1. PARAMETER SIMULASI

rho = 1.225;          % Massa jenis udara (kg/m^3)
R = 1.00;             % Jari-jari rotor (m)
A = pi * R^2;         % Luas sapuan rotor (m^2)

V = 5;                % Kecepatan angin (m/s)

blade_counts = [3 4 6];

duration = 60;        % Durasi simulasi (s)
dt = 0.01;            % Interval keluaran (s)

time = (0:dt:duration)';


%% 2. PARAMETER MEKANIS ROTOR

hub_inertia = 0.20;   % Inersia hub (kg.m^2)
blade_mass = 0.50;    % Massa satu bilah (kg)
hub_radius = 0.13;    % Jari-jari hub (m)

friction = 0.35;      % Torsi gesek (Nm)
damping = 0.06;       % Redaman viskos (Nm.s)


%% 3. PARAMETER KOEFISIEN TORSI

% Mengikuti parameterisasi model Python GUI_Coba.py

cq_max = [0.085 0.0975 0.127];

lambda_peak = [4.80 4.275 2.80];

sigma = [2.20 1.925 1.45];


%% 4. MENGHITUNG MOMEN INERSIA SATU BILAH

blade_inertia = blade_mass * ...
    (R^3 - hub_radius^3) / ...
    (3 * (R - hub_radius));


%% 5. PERSIAPAN HASIL SIMULASI

omega_results = zeros(length(time), 3);

omega_final = zeros(3, 1);


%% 6. SOLUSI DINAMIKA ROTASI MENGGUNAKAN ODE45

options = odeset( ...
    'RelTol', 1e-8, ...
    'AbsTol', 1e-10, ...
    'MaxStep', dt);


for k = 1:length(blade_counts)

    N = blade_counts(k);

    % Momen inersia total rotor
    I = hub_inertia + N * blade_inertia;

    % Kondisi awal kecepatan sudut
    omega_initial = 0;

    % Penyelesaian persamaan diferensial
    [~, solution] = ode45( ...
        @(t, omega) rotor_model( ...
            t, omega, V, rho, A, R, I, ...
            friction, damping, ...
            cq_max(k), lambda_peak(k), sigma(k)), ...
        time, omega_initial, options);

    % Menyimpan hasil kecepatan sudut
    omega_results(:, k) = solution;

    % Kecepatan sudut akhir
    omega_final(k) = solution(end);

end


%% 7. GRAFIK KECEPATAN SUDUT

figure('Name', 'HAWT Angular Velocity Simulation', ...
       'Color', 'white');

plot(time, omega_results(:,1), ...
    'LineWidth', 2);

hold on;

plot(time, omega_results(:,2), ...
    'LineWidth', 2);

plot(time, omega_results(:,3), ...
    'LineWidth', 2);

grid on;
box on;

xlabel('Time (s)');
ylabel('Angular Velocity (rad/s)');

title('Effect of Blade Number on Angular Velocity');

legend('3 Blades', '4 Blades', '6 Blades', ...
    'Location', 'best');

xlim([0 duration]);


%% 8. TABEL HASIL SIMULASI

results_table = table( ...
    blade_counts', ...
    omega_final, ...
    'VariableNames', { ...
        'Blade_Number', ...
        'Final_Angular_Velocity_rad_s'});

disp('==============================================');
disp('HAWT ANGULAR VELOCITY SIMULATION');
disp('==============================================');

disp(['Wind Speed: ', num2str(V), ' m/s']);
disp(['Duration: ', num2str(duration), ' seconds']);
disp(['Time Step: ', num2str(dt), ' seconds']);

disp(' ');
disp(results_table);


%% 9. EKSPOR DATA KE CSV

output_data = table( ...
    time, ...
    omega_results(:,1), ...
    omega_results(:,2), ...
    omega_results(:,3), ...
    'VariableNames', { ...
        'Time_s', ...
        'Omega_3_Blades', ...
        'Omega_4_Blades', ...
        'Omega_6_Blades'});

writetable(output_data, ...
    'MATLAB_HAWT_AngularVelocity.csv');

disp(' ');
disp('Simulasi selesai.');
disp('Data tersimpan: MATLAB_HAWT_AngularVelocity.csv');


%% ========================================================
% FUNGSI DINAMIKA ROTASI HAWT
%% ========================================================

function dwdt = rotor_model( ...
    t, omega, V, rho, A, R, I, ...
    friction, damping, ...
    cqmax, lambda_peak, sigma)

    % Tip Speed Ratio
    lambda = omega * R / V;

    % Koefisien torsi aerodinamis
    Cq = cqmax * exp( ...
        -0.5 * ((lambda - lambda_peak) / sigma)^2);

    % Torsi aerodinamis
    tau_aero = 0.5 * rho * A * V^2 * R * Cq;

    % Torsi hambatan mekanis
    tau_resistance = friction + damping * omega;

    % Torsi bersih
    tau_net = tau_aero - tau_resistance;

    % Hukum II Newton untuk gerak rotasi
    dwdt = tau_net / I;

end
