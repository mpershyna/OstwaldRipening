import scipy
import math
import matplotlib.pyplot as plt
import copy
import numpy as np

distribution_type = "custom_gaussian"
D_R = 0.07
r_array = np.linspace(1, 100, 200)
r_step = r_array[1] - r_array[0]
f_array_current = []
f_array_next = []
f_array_all = []
for i, r in enumerate(r_array):
    # if i <= 50:
    #     f_array_next.append(10)
    # else:
    #     f_array_next.append(0)
    if distribution_type == "exponential":
        f_array_next.append(1000 * math.e ** (-1 * r))
    if distribution_type == "smooth_uniform":
        f_array_next.append(1+(-1 / (1 + math.e ** (50 - r))))
    if distribution_type == "normal":
        sigma = 20
        f_array_next.append(1000 * (1/(sigma * math.sqrt(2 * math.pi))) * math.e ** (-0.5 * (r / sigma) ** 2))
    if distribution_type == "custom_gaussian":
        mu = 15.71
        sigma = 4.16
        f_array_next.append(80 * (1/(sigma * math.sqrt(2 * math.pi))) * math.e ** (-0.5 * ((r - mu) / sigma) ** 2))

t = 0
counter = 0
time_array = []
while t < 120:
    f_array_current = copy.deepcopy(f_array_next)
    r_star_numerator_integral = 0
    r_star_denominator_integral = 0
    for i, r in enumerate(r_array):
        r_star_numerator_integral += f_array_current[i] * r**2 * r_step
        r_star_denominator_integral += f_array_current[i] * r * r_step
    r_star = r_star_numerator_integral/r_star_denominator_integral
    for i, r in enumerate(r_array):
        if i != len(r_array) - 1:
            dr_dt = D_R * ((1/r_star) - (1/r))
            dr_dt_next = D_R * ((1/r_star) - (1/r_array[i+1]))
            df_dt = -1 * ((f_array_current[i+1] * dr_dt_next - f_array_current[i] * dr_dt) / r_step)
            f_array_next[i] = f_array_current[i] + df_dt
    for j in range(-1, -1 * len(f_array_current), -1):
        if f_array_current[j] > 0.0000001:
            last_nonzero_index = len(f_array_current) + j
            break
        else: 
            last_nonzero_index = len(f_array_current) - 1
    # print(last_nonzero_index)
    if counter % 960 == 0:
        analytic_solution_array = []
        phi = 0
        for i, r in enumerate(r_array):
            phi += r_step * (4 * math.pi / 3) * r**3 * f_array_current[i]
        delta = phi / (4 * math.pi * r_star**4)
        # plt.plot(r_array[:last_nonzero_index+1], f_array_current[:last_nonzero_index+1])
        # plt.title(f't = {t}')
        # plt.show()
        f_array_all.append(copy.deepcopy(f_array_current))
        time_array.append(t)
    t += 1/60
    counter += 1


for i in range(8):
    plt.plot(r_array, f_array_all[i])
plt.ylim(0, 10)
plt.xlim(0, 45)
plt.xlabel('Cluster Radius')
plt.ylabel('Count')
plt.show()

file_path_beginning = "924_1_22CrystalRadiusDistribution.txt" ## 5 pm on 9/25
# Open the text file 
with open(file_path_beginning, 'r') as file:
    beginning_sizes_str = file.read().splitlines()
beginning_sizes = [float(x) for x in beginning_sizes_str]
file_path_end = "CrystalSizesTimestep187.txt" ## 9 am on 9/30
# Open the text file 
with open(file_path_end, 'r') as file:
    end_sizes_str = file.read().splitlines()
end_sizes = [float(x) for x in end_sizes_str]
cube_root_crystal_sizes = [x ** (1/3) for x in end_sizes]
cube_root_crystal_sizes_cleaned = [x for x in cube_root_crystal_sizes if x > 6]
plt.plot(r_array, f_array_all[0], color = "darkgreen")
plt.plot(r_array, f_array_all[7], color = "darkblue")
plt.hist(beginning_sizes, bins = 10, color="green")
plt.hist(cube_root_crystal_sizes_cleaned, bins = 20, color= "blue")
plt.title(f'Blue line evolved to t = {round(time_array[7])} hours, D_R = {D_R}')
plt.xlim(4, 45)
plt.ylim(0, 12)
plt.xlabel("Cluster Radius")
plt.ylabel('Count')
plt.show()

