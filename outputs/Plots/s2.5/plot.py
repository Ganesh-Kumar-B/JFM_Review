import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.signal import savgol_filter


# --------------------------------------------------
# 1. Read simulation data
# --------------------------------------------------

def read_simulation_data(filename):
    data_rows = []
    start_reading = False

    with open(filename, 'r') as f:
        for line in f:
            if line.strip().startswith('convectime'):
                start_reading = True
                continue

            if not start_reading:
                continue

            try:
                values = [float(x) for x in line.split()]

                if len(values) == 9:
                    data_rows.append(values)

            except ValueError:
                continue

    data = np.array(data_rows)

    if data.size == 0:
        raise ValueError(f"No valid numerical data found in {filename}")

    t = 1 * data[:, 1]
    KE = 1* data[:, 7]

    return t, KE


t1000, KE1000 = read_simulation_data('output.21814.dat')
t2000, KE2000 = read_simulation_data('output.21815.dat')
t3500, KE3500 = read_simulation_data('output.21816.dat')

# --------------------------------------------------
# 2. Apply scaling (retain all data points)
# --------------------------------------------------

KE1000 = KE1000 #*0.000543044
KE2000 = KE2000 #*0.000271522
KE3500 = KE3500 #*0.000155155



# --------------------------------------------------
# 3. Smooth simulation data
# --------------------------------------------------

KE1000 = savgol_filter(KE1000, window_length=51, polyorder=3)
KE2000 = savgol_filter(KE2000, window_length=51, polyorder=3)
KE3500 = savgol_filter(KE3500, window_length=51, polyorder=3)


# --------------------------------------------------
# 4. Normalize using first 5 values of full dataset
# --------------------------------------------------
# KE1000_norm = KE1000 / np.mean(KE1000[10:15])
# KE2000_norm = KE2000 / np.mean(KE2000[10:15])

KE1000_norm = KE1000 / np.mean(KE1000[0:1])
KE2000_norm = KE2000 / np.mean(KE2000[0:1])
KE3500_norm = KE3500 / np.mean(KE3500[0:1])


# KE1000_norm = KE1000 / np.mean(KE1000[25:30])
# KE2000_norm = KE2000 / np.mean(KE2000[70:75])


# --------------------------------------------------
# 5. Read Mishra data
# --------------------------------------------------

def read_mishra_data(filename):
    df = pd.read_csv(filename)

    t = df.iloc[:, 0].to_numpy()
    epsilon = df.iloc[:, 1].to_numpy()

    return t, epsilon


tm1000, epsm1000 = read_mishra_data('Re_1000_mishra.csv')
tm2000, epsm2000 = read_mishra_data('Re_2000_mishra.csv')


# --------------------------------------------------
# 6. Normalize Mishra data using first value
# --------------------------------------------------

epsm1000_norm = epsm1000 / epsm1000[0]
epsm2000_norm = epsm2000 / epsm2000[0]


# --------------------------------------------------
# 7. Plot comparison
#    Ignore first 10 points only while plotting
# --------------------------------------------------

plt.figure(figsize=(9, 6))

# Present simulation results
plt.plot(t1000[1:], KE1000_norm[1:],color='blue', linestyle='-', linewidth=2,
         label=r'Present, $Re_\Gamma=1000$')

plt.plot(t2000[1:], KE2000_norm[1:],color='red', linestyle='-', linewidth=2,
         label=r'Present, $Re_\Gamma=2000$')

plt.plot(t3500[1:], KE3500_norm[1:],
         color='green', linestyle='-', linewidth=2,
         label=r'Present, $Re_\Gamma=3500$')

# Mishra results
plt.plot(tm1000, epsm1000_norm,
         color='blue', linestyle='--', linewidth=2,
         label=r'Mishra, $Re_\Gamma=1000$')

plt.plot(tm2000, epsm2000_norm,
         color='red', linestyle='--', linewidth=2,
         label=r'Mishra, $Re_\Gamma=2000$')


# --------------------------------------------------
# 8. Formatting
# --------------------------------------------------

plt.xlabel(r'$t$', fontsize=14)
plt.ylabel(r'$\epsilon/\epsilon_0$', fontsize=14)

plt.legend(fontsize=11)
plt.grid(True, alpha=0.3)

plt.tight_layout()

plt.savefig('Dissipation_Comparison_Mishra.png',
            dpi=300, bbox_inches='tight')

plt.show()