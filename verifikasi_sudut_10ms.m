
clc;
clear;
close all;

%% =========================================
% VERIFIKASI KECEPATAN SUDUT KINCIR ANGIN
% Kecepatan angin = 7 m/s
% ==========================================

%% PARAMETER SIMULASI
rho = 1.225;          % Massa jenis udara (kg/m^3)
R = 1.0;              % Jari-jari rotor (m)
A = pi * R^2;         % Luas sapuan rotor (m^2)

m_blade = 0.50;       % Massa satu bilah (kg)
r_hub = 0.13;         % Jari-jari hub (m)
I_hub = 0.20;         % Momen inersia hub (kg.m^2)

T_friction = 0.35;    % Torsi gesekan (Nm)
b = 0.06;             % Koefisien redaman (Nm.s)

V = 10;                % Kecepatan angin (m/s)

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

%% =========================================
% PERHITUNGAN KECEPATAN SUDUT
% ==========================================

omega_result = zeros(length(tspan), length(N_blade));
final_omega = zeros(1, length(N_blade));
final_rpm = zeros(1, length(N_blade));

figure('Name','Verifikasi Kecepatan Sudut 10 m/s');

hold on;
grid on;

for i = 1:length(N_blade)

    N = N_blade(i);

    % Panjang efektif bilah
    L = R - r_hub;

    % Momen inersia total
    I_total = I_hub + N * (m_blade * L^2 / 3);

    % Parameter koefisien torsi untuk konfigurasi bilah
    Cq = Cq_max(i);
    lambda_p = lambda_peak(i);
    sig = sigma(i);

    % Menyelesaikan persamaan diferensial menggunakan ode45
    [t, omega] = ode45( ...
        @(t,w) model_rotasi(w, rho, A, R, V, ...
        Cq, lambda_p, sig, T_friction, b, I_total), ...
        tspan, 0);

    % Menyimpan hasil
    omega_result(:,i) = omega;

    final_omega(i) = omega(end);
    final_rpm(i) = omega(end) * 60 / (2*pi);

    % Grafik kecepatan sudut
    plot(t, omega, 'LineWidth', 1.8, ...
        'DisplayName', sprintf('%d Bilah', N));

end

%% =========================================
% FORMAT GRAFIK
% ==========================================

title('Respons Kecepatan Sudut pada Kecepatan Angin 10 m/s');
xlabel('Waktu (s)');
ylabel('Kecepatan Sudut (rad/s)');

legend('Location','best');
xlim([0 60]);

hold off;

%% =========================================
% MENAMPILKAN HASIL AKHIR
% ==========================================

fprintf('\n============================================\n');
fprintf(' VERIFIKASI KECEPATAN SUDUT KINCIR ANGIN\n');
fprintf('============================================\n');

fprintf('Kecepatan angin : %.2f m/s\n', V);
fprintf('Durasi simulasi : %.2f s\n', t_end);
fprintf('Interval output : %.3f s\n', dt);

fprintf('\n--------------------------------------------\n');
fprintf('Jumlah Bilah | Omega Akhir | RPM Akhir\n');
fprintf('--------------------------------------------\n');

for i = 1:length(N_blade)

    fprintf('%12d | %11.4f | %9.2f\n', ...
        N_blade(i), final_omega(i), final_rpm(i));

end

fprintf('--------------------------------------------\n');

%% =========================================
% FUNGSI MODEL DINAMIKA ROTASI
% ==========================================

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
