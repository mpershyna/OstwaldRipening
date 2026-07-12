import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

for i in range(190):
    # Reading the file as a text file
    if i % 10 == 0:
        file_path = f"ClusterAnalysisCutoff1_53\\ClusterAnalysisCutoff1_53Frame{i}"
        with open(file_path, 'r') as file:
            lines = file.readlines()

        # Process the lines by splitting on spaces and extract values from the second column
        cluster_sizes = []
        for line in lines[2:]:  # Starting from the third line to skip headers
            parts = line.split()
            if len(parts) == 2:  # Ensure there are two parts in the line
                try:
                    value = int(parts[1])  # Get the second column value
                    if value >= 50:
                        cluster_sizes.append(value)
                except ValueError:
                    continue  # Skip lines where conversion to integer fails

        # Convert the results to a DataFrame
        numbers_df = pd.DataFrame(cluster_sizes, columns=["Values"])

        sns.displot(data = numbers_df, bins = 20, kde = True)
        axes = plt.gca()
        axes.set_ylim([0,20])
        plt.show()

        # # Plotting the histogram
        # plt.figure(figsize=(10, 6))
        # plt.hist(cluster_sizes, bins=40, range=(0,80000), edgecolor='black')
        # plt.title(f'Number of particles in cluster, frame={i}')
        # plt.xlabel('Value')
        # plt.ylabel('Frequency')
        # plt.grid(True)

        # # Display the histogram
        # plt.show()
