#Path to top-level do-dem directory - edit for your system.
path_to_dodem = '/Users/jmdunca2/do-dem/'
from sys import path as sys_path
sys_path.append(path_to_dodem+'/dodem/')

import time_interval_selection as tis

import pickle

key = '29-apr-21_1'

with open('/Users/jmdunca2/do-dem/reference_files/all_targets_postghost_postshut.pickle', 'rb') as f:
    data = pickle.load(f)

index = 0
tis.one_orbit_tis_wrapper(key, data, index, method='manual_regions', path_to_dodem=path_to_dodem)
