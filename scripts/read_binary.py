import numpy as np
import os

import numpy as np

filename_100 = "data/HGMTNEMAIQ_1st100.lor"
filename_100cut6 = "data/HGMTNEMAIQ_1st100cut6.lor"
filename_100cut12 = "data/HGMTNEMAIQ_1st100cut12.lor"
filename_100cut18 = "data/HGMTNEMAIQ_1st100cut18.lor"
filename_100cut24 = "data/HGMTNEMAIQ_1st100cut24.lor"
filename_100cut25 = "data/HGMTNEMAIQ_1st100cut25.lor"
filename_100cut27 = "data/HGMTNEMAIQ_1st100cut27.lor"
filename_100cut28 = "data/HGMTNEMAIQ_1st100cut28.lor"
filename_100cut29 = "data/HGMTNEMAIQ_1st100cut29.lor"

filename_1st1bil = "data/HGMTNEMAIQ_1st1bil.lor"
filename_1st1bilcut6 = "data/HGMTNEMAIQ_1st1bilcut6.lor"
filename_1st1bilcut12 = "data/HGMTNEMAIQ_1st1bilcut12.lor"
filename_1st1bilcut18 = "data/HGMTNEMAIQ_1st1bilcut18.lor"
filename_1st1bilcut24 = "data/HGMTNEMAIQ_1st1bilcut24.lor"
filename_1st1bilcut25 = "data/HGMTNEMAIQ_1st1bilcut25.lor"
filename_1st1bilcut27 = "data/HGMTNEMAIQ_1st1bilcut27.lor"
filename_1st1bilcut28 = "data/HGMTNEMAIQ_1st1bilcut28.lor"
filename_1st1bilcut29 = "data/HGMTNEMAIQ_1st1bilcut29.lor"

# Each LOR has 9 doubles
lor_size = 9
num_annihil_100 = 100000000
num_annihil_1bil = 1000000000

# Read file as double array
data_100 = np.fromfile(filename_100, dtype=np.float64)
data_100cut6 = np.fromfile(filename_100cut6, dtype=np.float64)
data_100cut12 = np.fromfile(filename_100cut12, dtype=np.float64)
data_100cut18 = np.fromfile(filename_100cut18, dtype=np.float64)
data_100cut24 = np.fromfile(filename_100cut24, dtype=np.float64)
data_100cut25 = np.fromfile(filename_100cut25, dtype=np.float64)
data_100cut27 = np.fromfile(filename_100cut27, dtype=np.float64)
data_100cut28 = np.fromfile(filename_100cut28, dtype=np.float64)
data_100cut29 = np.fromfile(filename_100cut29, dtype=np.float64)

data_1st1bil = np.fromfile(filename_1st1bil, dtype=np.float64)
data_1st1bilcut6 = np.fromfile(filename_1st1bilcut6, dtype=np.float64)
data_1st1bilcut12 = np.fromfile(filename_1st1bilcut12, dtype=np.float64)
data_1st1bilcut18 = np.fromfile(filename_1st1bilcut18, dtype=np.float64)
data_1st1bilcut24 = np.fromfile(filename_1st1bilcut24, dtype=np.float64)
data_1st1bilcut25 = np.fromfile(filename_1st1bilcut25, dtype=np.float64)
data_1st1bilcut27 = np.fromfile(filename_1st1bilcut27, dtype=np.float64)
data_1st1bilcut28 = np.fromfile(filename_1st1bilcut28, dtype=np.float64)
data_1st1bilcut29 = np.fromfile(filename_1st1bilcut29, dtype=np.float64)

# Reshape into rows of 9 doubles
lors_100 = data_100.reshape(-1, lor_size)
lors_100cut6 = data_100cut6.reshape(-1, lor_size)
lors_100cut12 = data_100cut12.reshape(-1, lor_size)
lors_100cut18 = data_100cut18.reshape(-1, lor_size)
lors_100cut24 = data_100cut24.reshape(-1, lor_size)
lors_100cut25 = data_100cut25.reshape(-1, lor_size)
lors_100cut27 = data_100cut27.reshape(-1, lor_size)
lors_100cut28 = data_100cut28.reshape(-1, lor_size)
lors_100cut29 = data_100cut29.reshape(-1, lor_size)

lors_1st1bil = data_1st1bil.reshape(-1, lor_size)
lors_1st1bilcut6 = data_1st1bilcut6.reshape(-1, lor_size)
lors_1st1bilcut12 = data_1st1bilcut12.reshape(-1, lor_size)
lors_1st1bilcut18 = data_1st1bilcut18.reshape(-1, lor_size)
lors_1st1bilcut24 = data_1st1bilcut24.reshape(-1, lor_size)
lors_1st1bilcut25 = data_1st1bilcut25.reshape(-1, lor_size)
lors_1st1bilcut27 = data_1st1bilcut27.reshape(-1, lor_size)
lors_1st1bilcut28 = data_1st1bilcut28.reshape(-1, lor_size)
lors_1st1bilcut29 = data_1st1bilcut29.reshape(-1, lor_size)

num_lors_100 = lors_100.shape[0]
num_lors_100cut6 = lors_100cut6.shape[0]
num_lors_100cut12 = lors_100cut12.shape[0]
num_lors_100cut18 = lors_100cut18.shape[0]
num_lors_100cut24 = lors_100cut24.shape[0]
num_lors_100cut25 = lors_100cut25.shape[0]
num_lors_100cut27 = lors_100cut27.shape[0]
num_lors_100cut28 = lors_100cut28.shape[0]
num_lors_100cut29 = lors_100cut29.shape[0]

num_lors_1st1bil = lors_1st1bil.shape[0]
num_lors_1st1bilcut6 = lors_1st1bilcut6.shape[0]
num_lors_1st1bilcut12 = lors_1st1bilcut12.shape[0]
num_lors_1st1bilcut18 = lors_1st1bilcut18.shape[0]
num_lors_1st1bilcut24 = lors_1st1bilcut24.shape[0]
num_lors_1st1bilcut25 = lors_1st1bilcut25.shape[0]
num_lors_1st1bilcut27 = lors_1st1bilcut27.shape[0]
num_lors_1st1bilcut28 = lors_1st1bilcut28.shape[0]
num_lors_1st1bilcut29 = lors_1st1bilcut29.shape[0]

print("total 100 lor eff: " + str(num_lors_100/num_annihil_100))
print("cut6 100 lor eff: " + str(num_lors_100cut6/num_annihil_100))
print("cut12 100 lor eff: " + str(num_lors_100cut12/num_annihil_100))
print("cut18 100 lor eff: " + str(num_lors_100cut18/num_annihil_100))
print("cut24 100 lor eff: " + str(num_lors_100cut24/num_annihil_100))
print("cut25 100 lor eff: " + str(num_lors_100cut25/num_annihil_100))
print("cut27 100 lor eff: " + str(num_lors_100cut27/num_annihil_100))
print("cut28 100 lor eff: " + str(num_lors_100cut28/num_annihil_100))
print("cut29 100 lor eff: " + str(num_lors_100cut29/num_annihil_100))

print("total 1bil lor eff: " + str(num_lors_1st1bil/num_annihil_1bil))
print("cut6 1bil lor eff: " + str(num_lors_1st1bilcut6/num_annihil_1bil))
print("cut12 1bil lor eff: " + str(num_lors_1st1bilcut12/num_annihil_1bil))
print("cut18 1bil lor eff: " + str(num_lors_1st1bilcut18/num_annihil_1bil))
print("cut24 1bil lor eff: " + str(num_lors_1st1bilcut24/num_annihil_1bil))
print("cut25 1bil lor eff: " + str(num_lors_1st1bilcut25/num_annihil_1bil))
print("cut27 1bil lor eff: " + str(num_lors_1st1bilcut27/num_annihil_1bil))
print("cut28 1bil lor eff: " + str(num_lors_1st1bilcut28/num_annihil_1bil))
print("cut29 1bil lor eff: " + str(num_lors_1st1bilcut29/num_annihil_1bil))