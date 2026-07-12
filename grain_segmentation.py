# Open the text file
file_path = "9_24Scan10ParticlePositionGrain" 
with open(file_path, 'r') as file:
    particles = file.readlines()
# for line in particles[:50]:
#     print(line.strip())  

## NOTE: FIRST 11 LINES OF FILE LOOK LIKE THIS:
# ITEM: TIMESTEP
# 0
# ITEM: NUMBER OF ATOMS
# 396264
# ITEM: BOX BOUNDS ff ff ff
# 0.194 202.752
# 0.197 202.752
# 5.149 95.85
# ITEM: ATOMS x y z StructureType quati quatj quatk quatw Grain id
# 40.678 129.206 51.063 1 0.3347709696 -0.3148657408 0.0472003776 0.8868822016 18 1
# 23.59 125.35 37.155 1 -0.0444935552 -0.1233658368 0.2047244672 0.9699943424 41 2

item_count = 3
timeStepsSeparated = []
for i, line in enumerate(particles):
    if line[:3] == "ITEM":
        item_count = (item_count + 1) % 4
    if item_count == 0:
        timeStepsSeparated.append([])
    timeStepsSeparated[-1].append(line + "\n")

print(timeStepsSeparated[2][:12])

    