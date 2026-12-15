
clc;
clear;
close all;

%% ========================================================
%  VERIFIKASI SIMULASI HAWT
%  Python RK4 vs MATLAB ode45
%  Jumlah bilah: 3, 4, dan 6
%  Kecepatan angin: 5 m/s
%% ========================================================

%% 1. PARAMETER MODEL FISIKA

rho = 1.225;          % Massa jenis udara (kg/m^3)
R = 1.00;             % Jari-jari rotor (m)
hub_radius = 0.13;    % Jari-jari hub (m)

blade_mass = 0.50;    % Massa satu bilah (kg)
hub_inertia = 0.20;   % Inersia hub (kg m^2)

friction_torque = 0.35;  % Torsi gesek (Nm)
damping = 0.06;          % Redaman viskos (Nm s)

A = pi * R^2;         % Luas sapuan rotor (m^2)

wind_speed = 5;       % Kecepatan angin (m/s)

blade_counts = [3 4 6];

%% 2. PARAMETER KOEFISIEN TORSI

cq_max = [0.085 0.0975 0.127];

lambda_peak = [4.80 4.275 2.80];

sigma = [2.20 1.925 1.45];

%% 3. MEMBACA DATA HASIL PYTHON

csv_file = 'simulation_compare.csv';

if ~isfile(csv_file)
    error(['File simulation_compare.csv tidak ditemukan. ', ...
        'Jalankan Compare All Blades pada Python terlebih dahulu.']);
end

python_data = readmatrix(csv_file, 'NumHeaderLines', 1);

% Menghapus baris yang tidak lengkap
python_data = python_data(all(isfinite(python_data), 2), :);

if size(python_data, 2) ~= 7 || size(python_data, 1) < 2
    error('Format CSV tidak sesuai atau data simulasi tidak lengkap.');
end

time = python_data(:,1);

if any(diff(time) <= 0)
    error('Data waktu Python harus meningkat secara berurutan.');
end

time_step = median(diff(time));

%% 4. INERSIA ROTOR

blade_inertia = blade_mass * ...
    (R^3 - hub_radius^3) / ...
    (3 * (R - hub_radius));

%% 5. PERSIAPAN HASIL VERIFIKASI

omega_matlab = cell(1,3);
torque_matlab = cell(1,3);

omega_python = cell(1,3);
torque_python = cell(1,3);

rmse_omega = zeros(3,1);
rmse_torque = zeros(3,1);

final_omega_python = zeros(3,1);
final_omega_matlab = zeros(3,1);

final_rpm_python = zeros(3,1);
final_rpm_matlab = zeros(3,1);

peak_torque_python = zeros(3,1);
peak_torque_matlab = zeros(3,1);

%% 6. SOLUSI NUMERIK MENGGUNAKAN ODE45

options = odeset( ...
    'RelTol', 1e-9, ...
    'AbsTol', 1e-11, ...
    'MaxStep', time_step);

for k = 1:3

    N = blade_counts(k);

    fprintf('\n====================================\n');
    fprintf('Simulasi MATLAB: %d bilah\n', N);
    fprintf('Kecepatan angin: %.2f m/s\n', wind_speed);

    % Momen inersia total
    inertia = hub_inertia + N * blade_inertia;

    % Data Python
    omega_python{k} = python_data(:, 2 + 2*(k-1));
    torque_python{k} = python_data(:, 3 + 2*(k-1));

    % Menyelesaikan persamaan dengan ode45
    [~, solution] = ode45( ...
        @(t,w) rotor_dynamics( ...
            t, w, N, wind_speed, inertia, ...
            rho, A, R, friction_torque, damping, ...
            cq_max(k), lambda_peak(k), sigma(k)), ...
        time, 0, options);

    omega_matlab{k} = solution(:,1);

    % Menghitung torsi aerodinamis MATLAB
    torque_matlab{k} = zeros(length(time),1);

    for j = 1:length(time)

        torque_matlab{k}(j) = aerodynamic_torque( ...
            omega_matlab{k}(j), ...
            wind_speed, rho, A, R, ...
            cq_max(k), lambda_peak(k), sigma(k));

    end

    % Menghitung RMSE kecepatan sudut
    rmse_omega(k) = sqrt(mean( ...
        (omega_python{k} - omega_matlab{k}).^2));

    % Menghitung RMSE torsi
    rmse_torque(k) = sqrt(mean( ...
        (torque_python{k} - torque_matlab{k}).^2));

    % Hasil akhir
    final_omega_python(k) = omega_python{k}(end);
    final_omega_matlab(k) = omega_matlab{k}(end);

    final_rpm_python(k) = ...
        final_omega_python(k) * 60 / (2*pi);

    final_rpm_matlab(k) = ...
        final_omega_matlab(k) * 60 / (2*pi);

    peak_torque_python(k) = max(torque_python{k});
    peak_torque_matlab(k) = max(torque_matlab{k});

    fprintf('Inersia rotor       : %.5f kg m^2\n', inertia);
    fprintf('Omega Python akhir  : %.6f rad/s\n', final_omega_python(k));
    fprintf('Omega MATLAB akhir  : %.6f rad/s\n', final_omega_matlab(k));
    fprintf('RMSE Omega          : %.8f rad/s\n', rmse_omega(k));
    fprintf('RMSE Torsi          : %.8f Nm\n', rmse_torque(k));

end

%% 7. GRAFIK PERBANDINGAN KECEPATAN SUDUT

figure('Name','Verifikasi Kecepatan Sudut');

for k = 1:3

    subplot(3,1,k);

    plot(time, omega_python{k}, '--', ...
        'LineWidth', 1.5);
    hold on;

    plot(time, omega_matlab{k}, '-', ...
        'LineWidth', 1.5);

    grid on;

    xlabel('Waktu (s)');
    ylabel('\omega (rad/s)');

    title(sprintf('%d Bilah - Perbandingan Kecepatan Sudut', ...
        blade_counts(k)));

    legend('Python RK4', 'MATLAB ode45', ...
        'Location', 'best');

end

%% 8. GRAFIK PERBANDINGAN TORSI

figure('Name','Verifikasi Torsi');

for k = 1:3

    subplot(3,1,k);

    plot(time, torque_python{k}, '--', ...
        'LineWidth', 1.5);
    hold on;

    plot(time, torque_matlab{k}, '-', ...
        'LineWidth', 1.5);

    grid on;

    xlabel('Waktu (s)');
    ylabel('\tau_a (Nm)');

    title(sprintf('%d Bilah - Perbandingan Torsi', ...
        blade_counts(k)));

    legend('Python RK4', 'MATLAB ode45', ...
        'Location', 'best');

end

%% 9. TABEL HASIL VERIFIKASI

verification_table = table( ...
    blade_counts', ...
    final_omega_python, ...
    final_omega_matlab, ...
    final_rpm_python, ...
    final_rpm_matlab, ...
    peak_torque_python, ...
    peak_torque_matlab, ...
    rmse_omega, ...
    rmse_torque, ...
    'VariableNames', { ...
    'Blades', ...
    'Omega_Python', ...
    'Omega_MATLAB', ...
    'RPM_Python', ...
    'RPM_MATLAB', ...
    'PeakTorque_Python', ...
    'PeakTorque_MATLAB', ...
    'RMSE_Omega', ...
    'RMSE_Torque'});

disp(' ');
disp('============================================');
disp('TABEL VERIFIKASI PYTHON DAN MATLAB');
disp('============================================');

disp(verification_table);

%% 10. MENYIMPAN TABEL HASIL

writetable(verification_table, ...
    'MATLAB_Verification_Results.csv');

fprintf('\nVerifikasi selesai.\n');
fprintf('Tabel disimpan sebagai MATLAB_Verification_Results.csv\n');


%% ========================================================
% FUNGSI 1: PERSAMAAN DINAMIKA ROTASI
%% ========================================================

function dwdt = rotor_dynamics( ...
    ~, omega, N, V, I, rho, A, R, ...
    friction, damping, cqmax, lambda_peak, sigma)

    tau_a = aerodynamic_torque( ...
        omega, V, rho, A, R, ...
        cqmax, lambda_peak, sigma);

    tau_resisting = friction + damping * omega;

    tau_net = tau_a - tau_resisting;

    dwdt = tau_net / I;

end


%% ========================================================
% FUNGSI 2: TORSI AERODINAMIS
%% ========================================================

function tau = aerodynamic_torque( ...
    omega, V, rho, A, R, ...
    cqmax, lambda_peak, sigma)

    lambda = omega * R / V;

    cq = cqmax * exp( ...
        -0.5 * ((lambda - lambda_peak) / sigma)^2);

    tau = 0.5 * rho * A * V^2 * R * cq;

end
