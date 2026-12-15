
import tkinter as tk
from tkinter import ttk, messagebox
import math
import csv
import shutil
import subprocess
from pathlib import Path


# ==========================================================
# 1. PARAMETER MODEL FISIKA
# ==========================================================

RHO = 1.225          # Massa jenis udara (kg/m^3)
RADIUS = 1.00        # Jari-jari rotor (m)
HUB_RADIUS = 0.13    # Jari-jari hub (m)

BLADE_MASS = 0.50    # Massa satu bilah (kg)
HUB_INERTIA = 0.20   # Momen inersia hub (kg m^2)

FRICTION_TORQUE = 0.35   # Torsi gesek (N m)
VISCOUS_DAMPING = 0.06   # Redaman viskos (N m s)

AREA = math.pi * RADIUS**2

# Parameter kurva koefisien torsi Cq.
# Nilai ini mengikuti parameterisasi awal paper:
# 3 dan 6 bilah: perkiraan pembacaan kurva literatur.
# 4 bilah: interpolasi antara konfigurasi 3 dan 5 bilah.
# Parameter ini masih perlu validasi lebih lanjut.

CQ_PARAMETERS = {
    3: {"cq_max": 0.085, "lambda_peak": 4.80, "sigma": 2.20},
    4: {"cq_max": 0.0975, "lambda_peak": 4.275, "sigma": 1.925},
    6: {"cq_max": 0.127, "lambda_peak": 2.80, "sigma": 1.45}
}

BASE_DIR = Path(__file__).resolve().parent

SINGLE_CSV = BASE_DIR / "simulation_single.csv"
COMPARE_CSV = BASE_DIR / "simulation_compare.csv"
GP_FILE = BASE_DIR / "plot_simulation.gp"


# ==========================================================
# 2. PERHITUNGAN MOMEN INERSIA
# ==========================================================

def calculate_blade_inertia():

    return (
        BLADE_MASS
        * (RADIUS**3 - HUB_RADIUS**3)
        / (3 * (RADIUS - HUB_RADIUS))
    )


def calculate_total_inertia(number_of_blades):

    blade_inertia = calculate_blade_inertia()

    total_inertia = (
        HUB_INERTIA
        + number_of_blades * blade_inertia
    )

    return total_inertia


# ==========================================================
# 3. KOEFISIEN TORSI AERODINAMIS
# ==========================================================

def calculate_cq(number_of_blades, omega, wind_speed):

    params = CQ_PARAMETERS[number_of_blades]

    cq_max = params["cq_max"]
    lambda_peak = params["lambda_peak"]
    sigma = params["sigma"]

    tip_speed_ratio = (omega * RADIUS) / wind_speed

    cq = cq_max * math.exp(
        -0.5 * ((tip_speed_ratio - lambda_peak) / sigma)**2
    )

    return cq


# ==========================================================
# 4. PERHITUNGAN TORSI
# ==========================================================

def calculate_aerodynamic_torque(
    number_of_blades,
    omega,
    wind_speed
):

    cq = calculate_cq(
        number_of_blades,
        omega,
        wind_speed
    )

    torque = (
        0.5
        * RHO
        * AREA
        * wind_speed**2
        * RADIUS
        * cq
    )

    return torque


# ==========================================================
# 5. PERSAMAAN DIFERENSIAL DINAMIKA ROTASI
# ==========================================================

def calculate_angular_acceleration(
    number_of_blades,
    omega,
    wind_speed
):

    inertia = calculate_total_inertia(number_of_blades)

    aerodynamic_torque = calculate_aerodynamic_torque(
        number_of_blades,
        omega,
        wind_speed
    )

    resisting_torque = (
        FRICTION_TORQUE
        + VISCOUS_DAMPING * omega
    )

    net_torque = aerodynamic_torque - resisting_torque

    angular_acceleration = net_torque / inertia

    return angular_acceleration


# ==========================================================
# 6. METODE RUNGE-KUTTA ORDE 4 (RK4)
# ==========================================================

def simulate_rotor(
    number_of_blades,
    wind_speed,
    duration,
    time_step
):

    inertia = calculate_total_inertia(number_of_blades)

    number_of_steps = math.ceil(duration / time_step)

    if number_of_steps > 100000:
        raise ValueError(
            "Jumlah langkah terlalu banyak. "
            "Gunakan timestep lebih besar."
        )

    h = duration / number_of_steps

    omega = 0.0
    time = 0.0

    results = []

    def derivative(current_omega):

        return calculate_angular_acceleration(
            number_of_blades,
            current_omega,
            wind_speed
        )

    for step in range(number_of_steps + 1):

        aerodynamic_torque = calculate_aerodynamic_torque(
            number_of_blades,
            omega,
            wind_speed
        )

        resisting_torque = (
            FRICTION_TORQUE
            + VISCOUS_DAMPING * omega
        )

        net_torque = aerodynamic_torque - resisting_torque

        rpm = omega * 60 / (2 * math.pi)

        results.append({
            "time": time,
            "omega": omega,
            "rpm": rpm,
            "torque": aerodynamic_torque,
            "net_torque": net_torque
        })

        if step == number_of_steps:
            break

        k1 = derivative(omega)

        k2 = derivative(
            omega + 0.5 * h * k1
        )

        k3 = derivative(
            omega + 0.5 * h * k2
        )

        k4 = derivative(
            omega + h * k3
        )

        omega = omega + (
            h / 6
        ) * (
            k1 + 2*k2 + 2*k3 + k4
        )

        time += h

    peak_torque = max(
        row["torque"] for row in results
    )

    final_result = results[-1]

    return {
        "blades": number_of_blades,
        "wind_speed": wind_speed,
        "inertia": inertia,
        "results": results,
        "peak_torque": peak_torque,
        "final_omega": final_result["omega"],
        "final_rpm": final_result["rpm"],
        "final_torque": final_result["torque"],
        "final_net_torque": final_result["net_torque"]
    }


# ==========================================================
# 7. EKSPOR DATA SINGLE SIMULATION
# ==========================================================

def export_single_csv(simulation):

    with open(SINGLE_CSV, "w", newline="") as file:

        writer = csv.writer(file)

        writer.writerow([
            "Time_s",
            "Angular_Velocity_rad_s",
            "RPM",
            "Aerodynamic_Torque_Nm",
            "Net_Torque_Nm"
        ])

        for row in simulation["results"]:

            writer.writerow([
                row["time"],
                row["omega"],
                row["rpm"],
                row["torque"],
                row["net_torque"]
            ])


# ==========================================================
# 8. EKSPOR DATA COMPARISON SIMULATION
# ==========================================================

def export_compare_csv(simulations):

    with open(COMPARE_CSV, "w", newline="") as file:

        writer = csv.writer(file)

        writer.writerow([
            "Time_s",
            "Omega_3",
            "Torque_3",
            "Omega_4",
            "Torque_4",
            "Omega_6",
            "Torque_6"
        ])

        for i in range(len(simulations[3]["results"])):

            row = [
                simulations[3]["results"][i]["time"]
            ]

            for blades in [3, 4, 6]:

                result = simulations[blades]["results"][i]

                row.extend([
                    result["omega"],
                    result["torque"]
                ])

            writer.writerow(row)


# ==========================================================
# 9. MENEMUKAN GNUPlot
# ==========================================================

def find_gnuplot():

    executable = shutil.which("gnuplot")

    if executable:
        return executable

    possible_paths = [
        Path(r"C:\Program Files\gnuplot\bin\gnuplot.exe"),
        Path(r"C:\Program Files (x86)\gnuplot\bin\gnuplot.exe")
    ]

    for path in possible_paths:

        if path.exists():
            return str(path)

    raise FileNotFoundError(
        "GNUplot tidak ditemukan. "
        "Pastikan GNUplot sudah terinstal dan PATH sudah diatur."
    )


# ==========================================================
# 10. GENERATE SCRIPT GNUPLOT
# ==========================================================

def run_gnuplot(csv_file, comparison=False):

    executable = find_gnuplot()

    data_path = csv_file.as_posix()

    if comparison:

        omega_curves = [
            f'"{data_path}" using 1:2 every ::1 with lines lw 2 title "3 Blades"',
            f'"{data_path}" using 1:4 every ::1 with lines lw 2 title "4 Blades"',
            f'"{data_path}" using 1:6 every ::1 with lines lw 2 title "6 Blades"'
        ]

        torque_curves = [
            f'"{data_path}" using 1:3 every ::1 with lines lw 2 title "3 Blades"',
            f'"{data_path}" using 1:5 every ::1 with lines lw 2 title "4 Blades"',
            f'"{data_path}" using 1:7 every ::1 with lines lw 2 title "6 Blades"'
        ]

        graph_title = "HAWT - Blade Comparison"

    else:

        omega_curves = [
            f'"{data_path}" using 1:2 every ::1 with lines lw 2 title "Angular Velocity"'
        ]

        torque_curves = [
            f'"{data_path}" using 1:4 every ::1 with lines lw 2 title "Aerodynamic Torque"'
        ]

        graph_title = "HAWT - Single Simulation"

    omega_plot = ", \\\n".join(omega_curves)
    torque_plot = ", \\\n".join(torque_curves)

    script = f"""
set terminal qt size 1000,720 font "Arial,10"
set datafile separator ","

set grid
set key outside
set multiplot layout 2,1 title "{graph_title}"

set xlabel "Time (s)"
set ylabel "Angular Velocity (rad/s)"
plot {omega_plot}

set xlabel "Time (s)"
set ylabel "Aerodynamic Torque (Nm)"
plot {torque_plot}

unset multiplot
pause mouse close
"""

    GP_FILE.write_text(script, encoding="utf-8")

    subprocess.Popen(
        [executable, str(GP_FILE)],
        cwd=str(BASE_DIR)
    )


# ==========================================================
# 11. FORMAT HASIL SIMULASI
# ==========================================================

def show_result(text):

    result_box.config(state="normal")
    result_box.delete("1.0", tk.END)
    result_box.insert(tk.END, text)
    result_box.config(state="disabled")


# ==========================================================
# 12. SINGLE SIMULATION
# ==========================================================

def run_single_simulation():

    try:

        blades = int(blade_var.get())
        wind_speed = float(wind_entry.get())
        duration = float(duration_entry.get())
        time_step = float(timestep_entry.get())

        validate_inputs(
            wind_speed,
            duration,
            time_step
        )

        simulation = simulate_rotor(
            blades,
            wind_speed,
            duration,
            time_step
        )

        export_single_csv(simulation)

        run_gnuplot(
            SINGLE_CSV,
            comparison=False
        )

        output = (
            "SINGLE SIMULATION RESULT\n"
            "================================\n\n"
            f"Number of Blades : {blades}\n"
            f"Wind Speed       : {wind_speed:.2f} m/s\n"
            f"Rotor Inertia    : {simulation['inertia']:.5f} kg m^2\n\n"
            f"Final Angular Velocity : "
            f"{simulation['final_omega']:.4f} rad/s\n"

            f"Final RPM              : "
            f"{simulation['final_rpm']:.2f} RPM\n"

            f"Peak Aerodynamic Torque: "
            f"{simulation['peak_torque']:.4f} Nm\n"

            f"Final Aerodynamic Torque: "
            f"{simulation['final_torque']:.4f} Nm\n"

            f"Final Net Torque       : "
            f"{simulation['final_net_torque']:.6f} Nm\n\n"

            "Data exported to simulation_single.csv"
        )

        show_result(output)

        status_label.config(
            text="Single simulation completed.",
            foreground="green"
        )

    except Exception as error:

        messagebox.showerror(
            "Simulation Error",
            str(error)
        )

        status_label.config(
            text="Simulation failed.",
            foreground="red"
        )


# ==========================================================
# 13. COMPARE ALL BLADES
# ==========================================================

def run_comparison():

    try:

        wind_speed = float(wind_entry.get())
        duration = float(duration_entry.get())
        time_step = float(timestep_entry.get())

        validate_inputs(
            wind_speed,
            duration,
            time_step
        )

        simulations = {}

        for blades in [3, 4, 6]:

            simulations[blades] = simulate_rotor(
                blades,
                wind_speed,
                duration,
                time_step
            )

        export_compare_csv(simulations)

        run_gnuplot(
            COMPARE_CSV,
            comparison=True
        )

        output = (
            "BLADE COMPARISON RESULT\n"
            "================================\n\n"
            f"Wind Speed: {wind_speed:.2f} m/s\n\n"
            f"{'BLADES':<10}{'OMEGA':<16}{'RPM':<14}{'PEAK TORQUE'}\n"
            f"{'':<10}{'(rad/s)':<16}{'':<14}{'(Nm)'}\n"
            "------------------------------------------------\n"
        )

        for blades in [3, 4, 6]:

            result = simulations[blades]

            output += (
                f"{blades:<10}"
                f"{result['final_omega']:<16.4f}"
                f"{result['final_rpm']:<14.2f}"
                f"{result['peak_torque']:.4f}\n"
            )

        output += (
            "\nData exported to simulation_compare.csv"
        )

        show_result(output)

        status_label.config(
            text="Blade comparison completed.",
            foreground="green"
        )

    except Exception as error:

        messagebox.showerror(
            "Comparison Error",
            str(error)
        )

        status_label.config(
            text="Comparison failed.",
            foreground="red"
        )


# ==========================================================
# 14. VALIDASI INPUT
# ==========================================================

def validate_inputs(wind_speed, duration, time_step):

    if not 1 <= wind_speed <= 30:
        raise ValueError(
            "Wind speed must be between 1 and 30 m/s."
        )

    if not 1 <= duration <= 300:
        raise ValueError(
            "Duration must be between 1 and 300 seconds."
        )

    if not 0 < time_step <= duration:
        raise ValueError(
            "Time step must be greater than 0 "
            "and not exceed the duration."
        )


# ==========================================================
# 15. GUI DESIGN
# ==========================================================

root = tk.Tk()

root.title("HAWT - Wind Rotation Simulator")
root.geometry("850x720")
root.resizable(False, False)


# Main title
title_label = tk.Label(
    root,
    text="HORIZONTAL AXIS WIND TURBINE",
    font=("Arial", 19, "bold")
)

title_label.pack(pady=(20, 5))


subtitle_label = tk.Label(
    root,
    text="Rotational Dynamics - RK4 Numerical Simulation",
    font=("Arial", 11)
)

subtitle_label.pack(pady=(0, 15))


# Input frame
input_frame = ttk.LabelFrame(
    root,
    text="Simulation Parameters",
    padding=15
)

input_frame.pack(
    fill="x",
    padx=30,
    pady=10
)


# Number of blades
ttk.Label(
    input_frame,
    text="Number of Blades:"
).grid(row=0, column=0, sticky="w", pady=8)

blade_var = tk.StringVar(value="3")

blade_menu = ttk.Combobox(
    input_frame,
    textvariable=blade_var,
    values=["3", "4", "6"],
    state="readonly",
    width=18
)

blade_menu.grid(
    row=0,
    column=1,
    padx=15,
    pady=8
)


# Wind speed
ttk.Label(
    input_frame,
    text="Wind Speed (m/s):"
).grid(row=1, column=0, sticky="w", pady=8)

wind_entry = ttk.Entry(
    input_frame,
    width=21
)

wind_entry.insert(0, "6")

wind_entry.grid(
    row=1,
    column=1,
    padx=15,
    pady=8
)


# Duration
ttk.Label(
    input_frame,
    text="Simulation Duration (s):"
).grid(row=2, column=0, sticky="w", pady=8)

duration_entry = ttk.Entry(
    input_frame,
    width=21
)

duration_entry.insert(0, "60")

duration_entry.grid(
    row=2,
    column=1,
    padx=15,
    pady=8
)


# Time step
ttk.Label(
    input_frame,
    text="Time Step (s):"
).grid(row=3, column=0, sticky="w", pady=8)

timestep_entry = ttk.Entry(
    input_frame,
    width=21
)

timestep_entry.insert(0, "0.01")

timestep_entry.grid(
    row=3,
    column=1,
    padx=15,
    pady=8
)


# Simulation buttons
button_frame = tk.Frame(root)

button_frame.pack(pady=15)


single_button = ttk.Button(
    button_frame,
    text="SINGLE SIMULATION",
    command=run_single_simulation
)

single_button.grid(
    row=0,
    column=0,
    padx=10,
    ipadx=12,
    ipady=8
)


compare_button = ttk.Button(
    button_frame,
    text="COMPARE ALL BLADES",
    command=run_comparison
)

compare_button.grid(
    row=0,
    column=1,
    padx=10,
    ipadx=12,
    ipady=8
)


# Results frame
result_frame = ttk.LabelFrame(
    root,
    text="Simulation Results",
    padding=15
)

result_frame.pack(
    fill="both",
    expand=True,
    padx=30,
    pady=10
)


result_box = tk.Text(
    result_frame,
    font=("Consolas", 10),
    height=15,
    wrap="none"
)

result_box.pack(
    fill="both",
    expand=True
)

result_box.insert(
    tk.END,
    "Simulation results will appear here."
)

result_box.config(state="disabled")


# Status label
status_label = ttk.Label(
    root,
    text="Ready to simulate.",
    foreground="blue"
)

status_label.pack(pady=10)


# Run application
root.mainloop()
