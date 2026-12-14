# Compressor and data formatter
# Takes .ldat file and converts to .bin list mode file

# Format output int16
# EL1, IDL1, EL2, IDL2, ER1, IDR1, ER2, IDR2, timediff, time

# TODO: timediff not yet implemented, only works for minipet currently

path = '/home/kale-chen/Documents/PET/MiniPET/singles/old/Run118_singles.ldat'
outpath = 'testcoinc.bin'

import numpy as np
import os
import energycal
import crosstalk
from tqdm import tqdm

row_size = 16
num_rows = os.path.getsize(path) // row_size
dtypes = np.dtype([('time', np.int64),('energy', np.float32), ('id', np.int32)])
data = np.memmap(path, dtype=dtypes, mode='r', shape=(num_rows,))
print(data[0:3])
print(num_rows)

# Generate temp file of coincidences, also computes photopeaks and energy calibration
chunk_size = 10000000  # or any size suitable for memory usage
coinc_counts = 0
t0 = data[0]['time']
temppath = os.path.join(os.path.dirname(__file__), 'temp.bin')
energies = [[] for _ in range(256)]
with open(temppath, 'w') as f:
    for start in tqdm(range(0, len(data), chunk_size)):
        chunk = np.array(data[start:start + chunk_size])
        chunk_ids = chunk['id'] % 1024
        chunk_ids_adj = np.where(chunk_ids < 512, chunk_ids - 256, chunk_ids - 384)
        chunk['id'] = chunk_ids_adj
        times = chunk['time']
        id_vals = chunk['id']
        dt = np.diff(times, prepend=times[0])
        group_boundaries = np.where(dt >= 10000)[0]
        group_starts = np.append(0, group_boundaries)
        group_ends = np.append(group_boundaries, len(chunk))
        for start_idx, end_idx in zip(group_starts[:-1], group_starts[1:]):
            group_ids = id_vals[start_idx:end_idx]
            if group_ids.size == 0:
                continue
            if np.any(group_ids < 128) and np.any(group_ids >= 128):
                coinc_counts += 1
                group_mask = (id_vals[start_idx:end_idx] < 128) | (id_vals[start_idx:end_idx] >= 128)
                coinc_events = chunk[start_idx:end_idx][group_mask]
                coinc_events.tofile(f)
            group_energies = chunk['energy'][start_idx:end_idx]
            max_energy_idx = np.argmax(group_energies)
            max_energy_id = group_ids[max_energy_idx]
            max_energy = group_energies[max_energy_idx]
            energies[max_energy_id].append(max_energy)
print(coinc_counts)
photopeaks = np.zeros(256)
for id in range(256):
    photopeaks[id] = energycal.fitphotopeak(energies[id])[0][1]
photopeaks.tofile(os.path.join(os.path.dirname(__file__), 'photopeaks.bin')) 

num_rows = os.path.getsize(path) // row_size
dtypes = np.dtype([('time', np.int64), 
                    ('energy', np.float32), 
                    ('id', np.int32)])
data = np.memmap(path, dtype=dtypes, mode='r', shape=(num_rows,))
print(data[0:3])
print(num_rows)
photopeaks = np.fromfile('photopeaks.bin')
escalars = energycal.obtainscalars(photopeaks)
