import matplotlib.pyplot as plt
import numpy as np
import os
from scipy.signal import savgol_filter

# ==================================================
# 1. Input files
# ==================================================

filename = 'fig_'

files = {
    1000: 'output.1000.dat',
    2000: 'output.2000.dat',
    3500: 'output.3500.dat'
}


# ==================================================
# 2. Function to read simulation data
# ==================================================

def read_data(filename):

    data_rows = []
    reading_data = False

    with open(filename, 'r') as f:

        for line in f:

            line = line.strip()

            if line.startswith("convectime"):
                reading_data = True
                continue

            if reading_data and line:

                values = line.split()

                if len(values) == 9:

                    try:
                        data_rows.append([float(x) for x in values])

                    except ValueError:
                        continue

    data = np.array(data_rows)

    if data.size == 0:
        raise ValueError(f"No valid numerical data found in {filename}")

    return data


# ==================================================
# 3. Load all three datasets
# ==================================================

data = {}

for Re, file in files.items():

    data[Re] = read_data(file)

    print(f"Loaded Re = {Re}: {len(data[Re])} data points")


# ==================================================
# 4. Calculate initial enstrophy extrapolation
# ==================================================

def calculate_initial_enstrophy(d):

    m = (
        d[10, 7]/d[1, 7] - d[5, 7]/d[1, 7]
    ) / (d[10, 1] - d[5, 1])

    c = d[5, 7]/d[1, 7] - m*d[5, 1]

    return c


# ==================================================
# 5. Extract time and normalised enstrophy
# ==================================================

def extract_enstrophy(d):

    c = calculate_initial_enstrophy(d)

    Time = d[:, 1]

    Enstrophy = d[:, 7]/d[1, 7]*(1.0/c)

    # Insert initial condition
    Time = np.insert(Time, 0, 0)
    Enstrophy = np.insert(Enstrophy, 0, 1)

    # Remove first two simulation points
    Time = np.delete(Time, slice(1, 3))
    Enstrophy = np.delete(Enstrophy, slice(1, 3))

    return Time, Enstrophy


results = {}

for Re, d in data.items():

    Time, Enstrophy = extract_enstrophy(d)

    results[Re] = (Time, Enstrophy)


# ==================================================
# 6. Savitzky-Golay filtering
# ==================================================

window_length = 51
polyorder = 3


def smooth_data(values):

    window = min(window_length, len(values))

    if window % 2 == 0:
        window -= 1

    if window <= polyorder:
        raise ValueError("Not enough data points for SG filtering.")

    return savgol_filter(
        values,
        window_length=window,
        polyorder=polyorder
    )


# Smooth all datasets

for Re in results:

    Time, Enstrophy = results[Re]

    Enstrophy_smooth = smooth_data(Enstrophy)

    results[Re] = (Time, Enstrophy_smooth)


# ==================================================
# 7. Create images folder
# ==================================================

image_folder = 'images'

if not os.path.exists(image_folder):
    os.makedirs(image_folder)


# ==================================================
# 8. Plot enstrophy evolution
# ==================================================

fig, ax1 = plt.subplots(figsize=(6, 4))

colors = {
    1000: 'blue',
    2000: 'red',
    3500: 'black'
}

for Re, (Time, Enstrophy) in results.items():

    ax1.plot(
        Time,
        Enstrophy,
        '-',
        color=colors[Re],
        linewidth=1.8,
        label=rf'$Re_\Gamma = {Re}$'
    )


# ==================================================
# 9. Plot formatting
# ==================================================

ax1.set_xlabel(r'$T$', fontsize=14)

ax1.set_ylabel(
    r'$E_\Omega/E_{\Omega 0}$',
    fontsize=14
)

ax1.set_xlim(0, 20)

ax1.grid(
    alpha=0.5,
    lw=0.5,
    ls='--',
    color='tab:gray'
)

ax1.legend(fontsize=11)

plt.tight_layout()


# ==================================================
# 10. Save figure
# ==================================================

image_path = os.path.join(
    image_folder,
    filename + 'Enstrophy_Re_1000_2000_3500.png'
)

plt.savefig(
    image_path,
    format='png',
    dpi=300,
    bbox_inches='tight'
)

plt.show()


# ==================================================
# 11. Print simulation information
# ==================================================

print("\n----------------------------------------")
print("       ENSTROPHY SIMULATION DATA")
print("----------------------------------------")

for Re, (Time, Enstrophy) in results.items():

    print(f"\nRe = {Re}")
    print("Number of points:", len(Time))
    print("Initial time:", Time[0])
    print("Final time:", Time[-1])
    print("Initial normalised enstrophy:", Enstrophy[0])
    print("Final normalised enstrophy:", Enstrophy[-1])

print("\nSG window length:", window_length)
print("SG polynomial order:", polyorder)

print("----------------------------------------")
print("Plot saved:", image_path)
print("----------------------------------------")
