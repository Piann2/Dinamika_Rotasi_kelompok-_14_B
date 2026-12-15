
clc;
clear;
close all;

%% =========================================
% VERIFIKASI TORSI AERODINAMIS KINCIR ANGIN
% Kecepatan angin = 5 m/s
% ==========================================

%% 1. PARAMETER SIMULASI

rho = 1.225;          % Massa jenis udara (kg/m^3)
R = 1.0;              % Jari-jari rotor (m)
A = pi * R^2;         % Luas sapuan rotor (m^2)

m_blade = 0.50;       % Massa satu bilah (kg)
r_hub = 0.13;         % Jari-jari hub (m)
I_hub = 0.20;         % Momen inersia hub (kg.m^2)

T_friction = 0.35;    % Torsi gesekan (Nm)
b = 0.06;             % Koefisien redaman (Nm.s)

V = 5;                % Kecepatan angin (m/s)

% Variasi jumlah bilah
N_blade = [3 4 6];

% Parameter koefisien torsi
Cq_max = [0.085 0.0975 0.127];
lambda_peak = [4.80 4.275 2.80];
sigma = [2.20 1.925 1.45];

% Durasi dan interval output
t_start = 0;
t_end = 60;
dt = 0.01;

tspan = t_start:dt:t_end;

%% 2. PENYIMPANAN HASIL

torque_result = zeros(length(tspan), length(N_blade));
omega_result = zeros(length(tspan), length(N_blade));

peak_torque = zeros(1, length(N_blade));
final_torque = zeros(1, length(N_blade));
time_peak = zeros(1, length(N_blade));

%% 3. PERHITUNGAN TORSI AERODINAMIS

figure('Name','Verifikasi Torsi Aerodinamis 5 m/s');

hold on;
grid on;

for i = 1:length(N_blade)

    N = N_blade(i);

    % Momen inersia total
    L = R - r_hub;
    I_total = I_hub + N * (m_blade * L^2 / 3);

    % Parameter koefisien torsi
    Cq = Cq_max(i);
    lambda_p = lambda_peak(i);
    sig = sigma(i);

    % Menyelesaikan persamaan dinamika rotasi
    [t, omega] = ode45( ...
        @(t,w) model_rotasi(w, rho, A, R, V, ...
        Cq, lambda_p, sig, T_friction, b, I_total), ...
        tspan, 0);

    % Menghitung tip speed ratio
    lambda = omega * R / V;

    % Menghitung koefisien torsi setiap waktu
    Cq_t = Cq * exp( ...
        -0.5 * ((lambda - lambda_p)/sig).^2);

    % Menghitung torsi aerodinamis
    T_aero = 0.5 * rho * A * V^2 * R .* Cq_t;

    % Menyimpan hasil
    omega_result(:,i) = omega;
    torque_result(:,i) = T_aero;

    % Mencari torsi maksimum
    [peak_torque(i), idx] = max(T_aero);

    time_peak(i) = t(idx);
    final_torque(i) = T_aero(end);

    % Menampilkan grafik
    plot(t, T_aero, 'LineWidth', 1.8, ...
        'DisplayName', sprintf('%d Bilah', N));

end

%% 4. FORMAT GRAFIK

title('Respons Torsi Aerodinamis pada Kecepatan Angin 5 m/s');
xlabel('Waktu (s)');
ylabel('Torsi Aerodinamis (N.m)');

legend('Location','best');
xlim([0 60]);

hold off;

%% 5. MENAMPILKAN HASIL SIMULASI

fprintf('\n============================================\n');
fprintf(' VERIFIKASI TORSI AERODINAMIS KINCIR ANGIN\n');
fprintf('============================================\n');

fprintf('Kecepatan angin : %.2f m/s\n', V);
fprintf('Durasi simulasi : %.2f s\n', t_end);
fprintf('Interval output : %.3f s\n', dt);

fprintf('\n------------------------------------------------------\n');
fprintf('Bilah | Torsi Puncak | Waktu Puncak | Torsi Akhir\n');
fprintf('------------------------------------------------------\n');

for i = 1:length(N_blade)

    fprintf('%5d | %12.4f | %12.2f | %11.4f\n', ...
        N_blade(i), peak_torque(i), ...
        time_peak(i), final_torque(i));

end

fprintf('------------------------------------------------------\n');

%% 6. FUNGSI MODEL DINAMIKA ROTASI

function domega = model_rotasi(w, rho, A, R, V, ...
    Cq_max, lambda_peak, sigma, T_friction, b, I_total)

    % Tip speed ratio
    lambda = w * R / V;

    % Koefisien torsi
    Cq = Cq_max * exp( ...
        -0.5 * ((lambda - lambda_peak)/sigma)^2);

    % Torsi aerodinamis
    T_aero = 0.5 * rho * A * V^2 * R * Cq;

    % Torsi hambatan mekanis
    T_resistance = T_friction + b*w;

    % Persamaan dinamika rotasi
    domega = (T_aero - T_resistance) / I_total;

end
