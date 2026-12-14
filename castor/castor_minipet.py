# Castor Streamlined

'''
Paths need to be specified
'''

names = ['coincp', 'coincp1']

data_dir = '/home/kale-chen/Documents/PET/Compton Reconstruction/data/'
config_dir = '/home/kale-chen/Documents/CASToR/castor_v3.2/config/scanner'
castor_dir = '/home/kale-chen/Documents/CASToR/castor_v3.2/build'
output_dir = '/home/kale-chen/Documents/CASToR/images/'


dim = (64, 64, 64)
vox = (1, 1,  1)
psf = 'gaussian,1.5,1.5,3'
post = 'gaussian,1.5,1.5,3'
num_iterations = 3

'''
Code begins here
'''

import os
import subprocess
from tqdm import tqdm
import numpy as np
import pandas as pd
import time
from tqdm import tqdm

geometry_file = '/home/kale-chen/Documents/PET/Compton Reconstruction/castor/minipet_lut.csv'

def geometry_to_lut():
    scanner = np.asarray(pd.read_csv(geometry_file, dtype='float32', delimiter=',', header=None))
    scanner.tofile(os.path.join(config_dir, 'minipet.lut'))

def write_hscan():
    with open(os.path.join(config_dir, 'minipet.hscan'), 'w') as f:
        f.write('scanner name: minipet\n' +
        'modality:    PET\n' +
        'description: This scanner description is based on an actual scanner, however, this implementation is not supported nor validated by its manufacturer.\n' +
        'scanner radius:    ' + '100' + '\n' +
        'number of rings in scanner:    64\n' +
        'number of elements:    256\n' +
        'number of layers:    1\n' +
        'number of crystals in layer(s):   256\n' +
        'crystals size depth:    3.2\n' +
        'crystals size transaxial:    3.2\n' +
        'crystals size axial:    3.2\n' +
        'voxels number transaxial:    256\n' +
        'voxels number axial:    256\n' + 
        'field of view transaxial:    4000\n' +
        'field of view axial:    4000\n' +
        'min angle difference:    0' )

def make_cdf(data_file, out_name, num_cols):
    if os.path.exists(os.path.join(output_dir, out_name) + '.cdf'):
        os.remove(os.path.join(output_dir, out_name) + '.cdf')
    num_rows = os.path.getsize(data_file) // (num_cols * 2)
    data = np.memmap(data_file, dtype = np.int16, mode = 'r', shape = (num_rows, num_cols))
    eventcount = 0
    for i in tqdm(range(0, num_rows, 1000000)):
        chunk = np.copy(data[i:i+1000000])
        # Structured array towrite has [time (uint32), idl (uint32), idr (uint32)]
        towrite = np.zeros((len(chunk)), dtype = [('time', 'uint32'), ('idl', 'uint32'), ('idr', 'uint32')])
        chunk[:, 1] = chunk[:, 1] + 128 # Convert to RecoID
        towrite['idl'] = chunk[:, 1].astype(np.uint32)
        towrite['idr'] = chunk[:, 3].astype(np.uint32)
        with open(os.path.join(output_dir, out_name) + '.cdf', 'ab') as f:
            towrite.tofile(f)
        eventcount += len(chunk)
    return eventcount

# make a cdh file by specifying the data file and hscan file
def make_cdh(num_rows, out_name, duration=10000, start_time=0):
    
    with open(os.path.join(output_dir, out_name + '.cdh'), 'w') as f:
        f.write('Data filename: ' + out_name + '.cdf\n' +
        'Number of events: '+  str(num_rows) + '\n' +
        'Data mode: list-mode\n' +
        'Data type: PET\n' +
        'Start time (s):' + str(start_time) + '\n' +
        'Duration (s): ' + str(duration) + '\n' +
        'Scanner name: minipet\n' +
        'List TOF measurement range (ps): 20000.\n'
        'Attenuation correction flag: 0\n'
        'Normalization correction flag: 0\n'
        'Scatter correction flag: 0\n'
        'Random correction flag: 0')

# run the castor recon command with the relevent address and info
def castor_recon(coinc_file_name, center):
    os.chdir(output_dir)
    subprocess.run(['castor-recon',
                    '-df', os.path.join(output_dir, coinc_file_name + '.cdh'),
                    '-dout', coinc_file_name,
                    '-vb' , '2',
                    '-it', f'{num_iterations}:16', 
                    '-conv', psf + '::psf', 
                    '-conv', post + '::post', 
                    '-vox', f'{vox[0]},{vox[1]},{vox[2]}', 
                    '-dim', f'{dim[0]},{dim[1]},{dim[2]}',
                    '-th', '4',
                    #'-atn', atn_file
                    # 'opt'
                    #'-frm', frames,
                    '-off', f'{center[0]},{center[1]},{center[2]}',
                    '-proj', 'joseph'
                    ])

geometry_to_lut()
write_hscan()
try:
    os.mkdir(output_dir)
except FileExistsError:
    pass
start = time.time()
times = []
num_events = []
for name in names:
    data_file = os.path.join(data_dir, name + '.bin')
    num_rows = make_cdf(data_file, name, 6)
    make_cdh(num_rows, name, duration = 1000, start_time = 0)
    castor_recon(name, (0, 0, 0))

