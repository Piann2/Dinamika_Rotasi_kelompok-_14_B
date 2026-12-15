
clc;
clear;
close all;

%% ========================================================
% VERIFIKASI TORSI AERODINAMIS HAWT
% Python RK4 vs MATLAB ode45
%
% Jumlah bilah     : 3, 4, 6
% Kecepatan angin  : 5 m/s
% Durasi           : 60 detik
% Time step output : 0.01 detik
%% ========================================================


%% 1. PARAMETER SIMULASI

rho = 1.225;          % Massa jenis udara (kg/m^3)
R = 1.00;             % Jari-jari rotor (m)
hub_radius = 0.13;    % Jari-jari hub (m)

A = pi * R^2;         % Luas sapuan rotor (m^2)

V = 5;                % Kecepatan angin (m/s)

duration = 60;        % Durasi simulasi (s)
dt = 0.01;            % Time step keluaran (s)

blade_counts = [3 4 6];


%% 2. PARAMETER MEKANIS ROTOR

blade_mass = 0.50;    % Massa satu bilah (kg)
hub_inertia = 0.20;   % Inersia hub (kg.m^2)

friction = 0.35;      % Torsi gesek (Nm)
damping = 0.06;       % Redaman viskos (Nm.s)


%% 3. PARAMETER KOEFISIEN TORSI

% Parameterisasi yang sama dengan GUI_Coba.py

cq_max = [0.085 0.0975 0.127];

lambda_peak = [4.80 4.275 2.80];

sigma = [2.20 1.925 1.45];


%% 4. MEMBACA DATA HASIL PYTHON

script_folder = fileparts(mfilename('fullpath'));

csv_file = fullfile(script_folder, ...
    'simulation_compare.csv');

if ~isfile(csv_file)

    error(['simulation_compare.csv tidak ditemukan. ', ...
        'Jalankan Compare All Blades pada Python terlebih dahulu.']);

end

python_data = readmatrix(csv_file, ...
    'NumHeaderLines', 1);

if size(python_data,2) ~= 7 || ...
        size(python_data,1) < 2 || ...
        any(~isfinite(python_data(:)))

    error('Format atau isi CSV Python tidak sesuai.');

end

time = python_data(:,1);

if abs(time(1)) > 1e-10 || ...
        abs(time(end)-duration) > 1e-8

    error('Durasi CSV tidak sesuai dengan durasi 60 detik.');

end

if any(abs(diff(time)-dt) > 1e-7)

    error('Time step CSV tidak sesuai dengan 0.01 detik.');

end


%% 5. PERSIAPAN DATA

torque_python = cell(1,3);
torque_matlab = cell(1,3);

omega_python = cell(1,3);
omega_matlab = cell(1,3);

rmse_torque = zeros(3,1);
max_error = zeros(3,1);

peak_python = zeros(3,1);
peak_matlab = zeros(3,1);

final_python = zeros(3,1);
final_matlab = zeros(3,1);


%% 6. VERIFIKASI MENGGUNAKAN ODE45

options = odeset( ...
    'RelTol', 1e-8, ...
    'AbsTol', 1e-10, ...
    'MaxStep', dt);

% Hitung momen inersia satu bilah

blade_inertia = blade_mass * ...
    (R^3 - hub_radius^3) / ...
    (3 * (R - hub_radius));


for k = 1:3

    N = blade_counts(k);

    % Momen inersia total rotor

    I = hub_inertia + N * blade_inertia;


    % Mengambil data Python

    omega_python{k} = python_data(:,2 + 2*(k-1));

    torque_python{k} = python_data(:,3 + 2*(k-1));


    % Menyelesaikan dinamika rotasi dengan ode45

    [~, solution] = ode45( ...
        @(t,omega) rotor_dynamics( ...
            t, omega, V, rho, A, R, I, ...
            friction, damping, ...
            cq_max(k), lambda_peak(k), sigma(k)), ...
        time, 0, options);


    omega_matlab{k} = solution(:,1);


    % Menghitung torsi aerodinamis MATLAB

    torque_matlab{k} = calculate_torque( ...
        omega_matlab{k}, V, rho, A, R, ...
        cq_max(k), lambda_peak(k), sigma(k));


    % Menghitung galat torsi

    error_torque = torque_python{k} - torque_matlab{k};

    rmse_torque(k) = sqrt(mean(error_torque.^2));

    max_error(k) = max(abs(error_torque));


    % Torsi puncak dan torsi akhir

    peak_python(k) = max(torque_python{k});

    peak_matlab(k) = max(torque_matlab{k});

    final_python(k) = torque_python{k}(end);

    final_matlab(k) = torque_matlab{k}(end);

end


%% 7. GRAFIK VERIFIKASI TORSI

figure( ...
    'Name','HAWT Torque Verification', ...
    'Color','white', ...
    'Position',[100 100 950 750]);


for k = 1:3

    subplot(3,1,k);

    plot(time, torque_python{k}, ...
        '--', 'LineWidth', 1.7);

    hold on;

    plot(time, torque_matlab{k}, ...
        '-', 'LineWidth', 1.7);

    grid on;
    box on;

    xlabel('Time (s)');

    ylabel('Aerodynamic Torque (Nm)');

    title(sprintf('%d-Blade Rotor: Torque Verification', ...
        blade_counts(k)));

    legend('Python RK4','MATLAB ode45', ...
        'Location','best');

    xlim([0 duration]);

end

sgtitle('Python and MATLAB Torque Comparison');


%% 8. TABEL HASIL VERIFIKASI

verification_table = table( ...
    blade_counts', ...
    peak_python, ...
    peak_matlab, ...
    final_python, ...
    final_matlab, ...
    rmse_torque, ...
    max_error, ...
    'VariableNames', { ...
        'Blade_Number', ...
        'Peak_Torque_Python_Nm', ...
        'Peak_Torque_MATLAB_Nm', ...
        'Final_Torque_Python_Nm', ...
        'Final_Torque_MATLAB_Nm', ...
        'RMSE_Torque_Nm', ...
        'Maximum_Error_Nm'});


disp('==============================================');
disp('HAWT TORQUE VERIFICATION RESULTS');
disp('==============================================');

disp(['Wind Speed: ', num2str(V), ' m/s']);

disp(['Duration: ', num2str(duration), ' seconds']);

disp(['Time Step: ', num2str(dt), ' seconds']);

disp(' ');

disp(verification_table);


%% 9. EKSPOR HASIL VERIFIKASI

writetable(verification_table, ...
    fullfile(script_folder, ...
    'MATLAB_Torque_Verification.csv'));


disp(' ');
disp('Verifikasi torsi selesai.');

disp('Tabel hasil tersimpan sebagai:');

disp('MATLAB_Torque_Verification.csv');


%% ========================================================
% FUNGSI 1: DINAMIKA ROTASI
%% ========================================================

function dwdt = rotor_dynamics( ...
    ~, omega, V, rho, A, R, I, ...
    friction, damping, ...
    cqmax, lambda_peak, sigma)

    tau_aero = calculate_torque( ...
        omega, V, rho, A, R, ...
        cqmax, lambda_peak, sigma);

    tau_resistance = friction + damping * omega;

    tau_net = tau_aero - tau_resistance;

    dwdt = tau_net / I;

end


%% ========================================================
% FUNGSI 2: TORSI AERODINAMIS
%% ========================================================

function tau = calculate_torque( ...
    omega, V, rho, A, R, ...
    cqmax, lambda_peak, sigma)

    lambda = omega .* R ./ V;

    Cq = cqmax .* exp( ...
        -0.5 .* ((lambda-lambda_peak)./sigma).^2);

    tau = 0.5 .* rho .* A .* V.^2 .* R .* Cq;

end

