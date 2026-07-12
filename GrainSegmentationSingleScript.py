import numpy as np
import math
import scipy
import matplotlib.pyplot as plt
import scipy.signal

## CONSTANTS
last_timestep_to_analyze = 1 ## the analysis goes up to but does not include this timestep, 
    ## "all" means all timesteps in file will be analyzed

# Open the text file
# USE THE LAMMPS DUMP FILE FORMAT TO EXPORT DATA FROM OVITO AFTER DOING GRAIN SEGMENTATION IN OVITO
file_path = "9_24Scan10ParticlePositionGrain" 
with open(file_path, 'r') as file:
    particles = file.read().splitlines()

print("Data file loaded in")

# separating the different timesteps

timeStepsSeparated = []
for i, line in enumerate(particles):
    if line == "ITEM: TIMESTEP":
        timeStepsSeparated.append([])
    timeStepsSeparated[-1].append(line)
print('Timesteps separated')

if last_timestep_to_analyze == "all":
    last_timestep_to_analyze = len(timeStepsSeparated)
list_of_clusters_per_timestep = []
for timestep in range(0,last_timestep_to_analyze):
    print(f'Starting to analyze timestep {timestep}')

    # separating the different crystals (given by grain segmentation) within timestep
    # this creates a list of length equal to the number of timesteps
    # each entry in the list is a dictionary corresponding to that timestep
    # the keys in the dictionary are the cluster numbers as outputted by grain segmentation
    # the values in the dictionary are tuples of the form ((x, y, z), (quati, quatj, quatk, quatw)) for each particle in the cluster
    data = timeStepsSeparated[timestep]
    clusters = dict()
    for i in range(9, len(data)):
        split_line = data[i].split()
        x = float(split_line[0])
        y = float(split_line[1])
        z = float(split_line[2])
        quati = float(split_line[4])
        quatj = float(split_line[5])
        quatk = float(split_line[6])
        quatw = float(split_line[7])
        cluster = float(split_line[-2])
        if cluster not in clusters:
            clusters[cluster] = set()
        clusters[cluster].add(((x, y, z), (quati, quatj, quatk, quatw)))
    list_of_clusters_per_timestep.append(clusters)
    print("Clusters sorted into a dictionary of cluster ID and particles in cluster")

    ## create a dictionary where the keys are the Grain IDs and the value is the (x,y,z) of the grains average location
    cluster_mean_location = dict()
    for cluster_id, cluster_info in clusters.items():
        x_locs = []
        y_locs = []
        z_locs = []
        for location, orientation in cluster_info:
            x_locs.append(location[0])
            y_locs.append(location[1])
            z_locs.append(location[2])
        mean_x = sum(x_locs) / len(x_locs)
        mean_y = sum(y_locs) / len(y_locs)
        mean_z = sum(z_locs) / len(z_locs)
        cluster_mean_location[cluster_id] = (mean_x, mean_y, mean_z)
    print("Created a dictionary of mean cluster locations")

    ## create a matrix showing the distance between all of the grains
    def calc_distance(grain_one, grain_two):
        loc_one = cluster_mean_location[grain_one]
        loc_two = cluster_mean_location[grain_two]
        distance = math.sqrt((loc_one[0] - loc_two[0])**2 + (loc_one[1] - loc_two[1])**2 + (loc_one[2] - loc_two[2])**2)
        return distance

    grain_distance_matrix = []
    for i in range(0, len(clusters)):
        row = []
        for j in range(0, len(clusters)):
            if i == 0 or j == 0:
                row.append(0)
            else:
                row.append(calc_distance(i, j))
        grain_distance_matrix.append(row)

    min_distance = 99999999
    min_index = 0
    for index, distance in enumerate(grain_distance_matrix[100]):
        if distance != 0 and distance < min_distance:
            min_distance = distance
            min_index = index
    print("Created matrix showing distance between grains")

    # code for determining if two grains are in the same crystal

    def determine_if_same_crystal(grain_id1, grain_id2):
        angle_range = np.linspace(0, 180, num = 360)
        grain_ids = [grain_id1, grain_id2]
        results = []
        for grain_id in grain_ids:
            cluster = clusters[grain_id]
            quaternionAngleVector = []
            i = 0
            for loc, orient in cluster:
                i += 10
                quati = orient[0]
                quatj = orient[1]
                quatk = orient[2]
                quatw = orient[3]
                omega = math.acos(quatw)
                angle = omega * 2
                vector = (quati/math.sin(omega), quatj/math.sin(omega), quatk/math.sin(omega))
                quaternionAngleVector.append((angle, vector))
            rotation_angle_histogram = dict()
            for i in range(len(angle_range) - 1):
                count = 0
                for j in range(len(quaternionAngleVector)):
                    if quaternionAngleVector[j][0] * 180 / math.pi >= angle_range[i] and quaternionAngleVector[j][0] * 180/math.pi < angle_range[i+1]:
                        count += 1
                rotation_angle_histogram[angle_range[i]] = count

            angle_peaks = []
            for i in range(3, len(angle_range) - 4):
                result = [rotation_angle_histogram[angle_range[i]] >= rotation_angle_histogram[angle_range[i + k]] for k in [-3,-2,-1,1,2,3]]
                if sum(result) == 6 and rotation_angle_histogram[angle_range[i]] >= (1/40) * len(clusters[grain_id]):
                    peak_angle = angle_range[i]
                    peak_angle_count = rotation_angle_histogram[angle_range[i]]
                    angle_peaks.append((peak_angle, peak_angle_count))

            results.append(angle_peaks)
        for i in range(min(len(results[0]), len(results[1]))):
            if abs(results[0][i][0] - results[1][i][0]) > 1.2:
                return False
            
        return True

    def find_closest_grains(grain_id, n=10):
        values = grain_distance_matrix[int(grain_id)]
        values_array = np.array(values)
        non_zero_indices = np.where(values_array != 0)[0]
        non_zero_values = values_array[non_zero_indices]
        smallest_indices_in_non_zero = np.argsort(non_zero_values)[:n]
        smallest_indices = non_zero_indices[smallest_indices_in_non_zero]
        return smallest_indices.tolist()

    # Find the indices of the 10 smallest non-zero values
    # smallest_indices = find_closest_grains(104, 10)

    ## Initial combining of grains into larger crystals based on quaternion orientations
    cluster_ids = set()
    for cluster_id in clusters.keys():
        cluster_ids.add(cluster_id)
    cluster_ids.discard(0) # grain 0 is weird so we are ignoring it
    combined_crystals = dict() # keys: numbering of crystals, values: set of grains in that crystal (set of integers)
    crystal_id = 1
    while cluster_ids:
        current_grain = cluster_ids.pop()
        current_crystal_set = set()
        current_crystal_set.add(current_grain)
        closest_grains = find_closest_grains(current_grain, 10)
        grains_to_analyze_queue = []
        for grain_id in closest_grains:
            if grain_id in cluster_ids:
                if determine_if_same_crystal(current_grain, grain_id):
                    grains_to_analyze_queue.append(grain_id)
                    cluster_ids.discard(grain_id)
        while grains_to_analyze_queue:
            current_grain = grains_to_analyze_queue.pop()
            current_crystal_set.add(current_grain)
            closest_grains = find_closest_grains(current_grain, 5)
            for grain_id in closest_grains:
                if grain_id in cluster_ids:
                    if determine_if_same_crystal(current_grain, grain_id):
                        grains_to_analyze_queue.append(grain_id)
                        cluster_ids.discard(grain_id)
        for grain_id in current_crystal_set:
            cluster_ids.discard(grain_id)
        combined_crystals[crystal_id] = current_crystal_set
        crystal_id += 1
    print(f"Current number of combined crystals: {len(combined_crystals)}")

    ## More combining of grains into crystals based on mean location
    def calc_crystal_mean_loc(crystal_id):
        grain_set = combined_crystals[crystal_id]
        x_locs = []
        y_locs = []
        z_locs = []
        for grain_id in grain_set:
            cluster_info = clusters[grain_id]
            for location, orientation in cluster_info:
                x_locs.append(location[0])
                y_locs.append(location[1])
                z_locs.append(location[2])
        mean_x = sum(x_locs) / len(x_locs)
        mean_y = sum(y_locs) / len(y_locs)
        mean_z = sum(z_locs) / len(z_locs)
        return (mean_x, mean_y, mean_z)

    def calc_distance_between_crystals(crystal_id1, crystal_id2):
        location1 = calc_crystal_mean_loc(crystal_id1)
        location2 = calc_crystal_mean_loc(crystal_id2)
        result = math.sqrt((location1[0] - location2[0])**2 + (location1[1] - location2[1])**2 + (location1[2] - location2[2])**2)
        return result

    close_crystal_pairs = set()
    for i in range(1, len(combined_crystals.keys()) + 1):
        for j in range(1, len(combined_crystals.keys()) + 1):
            distance = calc_distance_between_crystals(i, j)
            if distance < 12 and distance != 0:
                close_crystal_pairs.add((min(i, j), max(i, j)))
    from collections import defaultdict
    def combine_tuples(tuples):
        graph = defaultdict(set)
        for a, b in tuples:
            graph[a].add(b)
            graph[b].add(a)
        def dfs(node, visited, component):
            visited.add(node)
            component.add(node)
            for neighbor in graph[node]:
                if neighbor not in visited:
                    dfs(neighbor, visited, component)
        visited = set()
        components = []
        for node in graph:
            if node not in visited:
                component = set()
                dfs(node, visited, component)
                components.append(component)
        return components
    crystals_to_combine = combine_tuples(close_crystal_pairs)
    for set_of_crystals in crystals_to_combine:
        list_of_crystals = list(set_of_crystals)
        list_of_crystals.sort()
        for i in range(0, len(list_of_crystals) - 1):
            combined_crystals[list_of_crystals[-1]].update(combined_crystals[list_of_crystals[i]])
            del combined_crystals[list_of_crystals[i]]
    print(f'Current number of combined crystals is: {len(combined_crystals)}')

    ## Creating a top-down view of the combined crystals
    all_x_values = []
    all_y_values = []
    all_z_values = []
    all_crystal_values = []
    for crystal_id, crystal_grains in combined_crystals.items():
        x_values = []
        y_values = []
        z_values = []
        crystal_values = []
        for grain_id in crystal_grains:
            for location, orientation in clusters[grain_id]:
                x_values.append(location[0])
                y_values.append(location[1])
                z_values.append(location[2])
                crystal_values.append(crystal_id)
        all_x_values.extend(x_values)
        all_y_values.extend(y_values)
        all_z_values.extend(z_values)
        all_crystal_values.extend(crystal_values)
        plt.scatter(x_values, y_values, c=np.random.rand(3,), s = 1, alpha = 0.5)
    plt.show()

    # creates a text file containing the combined crystals that can be viewed in Ovito
    data = np.column_stack((all_x_values, all_y_values, all_z_values, all_crystal_values))
    output_file = f"grain_separationTimestep{timestep}.txt"
    #np.savetxt(output_file, data, fmt='%.6f', delimiter='\t', header='x\ty\tz\tCrystal', comments='')

    ## Creating a histogram of the crystal sizes
    crystal_sizes = []
    for crystal_id, crystal_grains in combined_crystals.items():
        count = 0
        for grain_id in crystal_grains:
            for location, orientation in clusters[grain_id]:
                count += 1
        crystal_sizes.append(count)
    plt.hist([x ** (1/3) for x in crystal_sizes], bins = 20)
    plt.title('Crystal Size Distribution')
    plt.xlabel('Cube root of # of particles in crystal')
    plt.ylabel('Count')
    plt.savefig('Crystal Size Histogram')
    plt.show()




            


    


