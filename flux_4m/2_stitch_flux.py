import mantid
from mantid.simpleapi import *
from reduction_workflow.instruments.sans.sns_command_interface import *
config = ConfigService.Instance()
config['instrumentName']='EQSANS'
from datetime import datetime
#INCLUDE: Necessary for creating a mask of back tubes
from numpy import arange, zeros
import numpy as np
#from LargeScaleStructures.data_stitching import DataSet, Stitcher
from drtsans.stitch import stitch_profiles
from drtsans.dataobjects import save_iqmod, IQmod, load_iqmod
from enum import Enum
import csv

class HeaderType(Enum):
    MANTID_ASCII = "MantidAscii"
    PANDAS = "Pandas"

# Need a new functino to load three col data
def load_iq(file, sep=" ", header_type=HeaderType.PANDAS.value):
    if header_type == HeaderType.MANTID_ASCII.value:
        q=[]
        inten = []
        dinten = []
        dq = []
        with open(file, 'r') as csvfile:
            data = csv.reader(csvfile, delimiter=sep)
            # skip two rows
            next(data, None)
            next(data, None)
            for row in data:
                q.append(float(row[0]))
                inten.append(float(row[1]))
                dinten.append(float(row[2]))
                if len(row) == 4 :
                    dq.append(float(row[3]))
                else:
                    dq.append(1)
        return IQmod(inten, dinten, q, dq)

    else:
        return IQmod.read_csv(file, sep=sep)

   

outputpath = "/SNS/EQSANS/shared/NeXusFiles/EQSANS/2025B_mp/flux_4m/"
os.chdir(outputpath)
wksname_base = "beamprofile_2025b_"
prefix_fn = wksname_base + 'scaled_' 
suffix_fn = '.txt'
# stitch only followings
WL_list = ['0o5a', '1a', '2.5a', '4a', '6a', '8a', '10a', '12a', '14a', '16a', '18a']
qi = [ 1.5, 3  , 4.5, 6.5,8.5, 10.5, 12.5, 14.5, 16.5, 18.5]
qf = [ 2  , 3.5, 5.0, 7.0,  9,  11,   13,    15,  17,   19]

ref = prefix_fn + WL_list[0] + suffix_fn
n=0
while n < len(WL_list)-1:
    name2 = prefix_fn + WL_list[n+1] + suffix_fn
    print('.....', WL_list[n+1], qi[n], qf[n], ref)
    iq= load_iq(name2, sep=',', header_type ='MantidAscii') # header_type = ['MantidAscii' or 'Pandas']
    if n==0:
        # this is used only for the first time.
        # when saved using save_iqmod, it uses sep='\t'
        refiq = load_iq(ref, sep=',', header_type= 'MantidAscii')
    else:
        refiq = load_iqmod(ref, sep='\t', header_type= 'MantidAscii')
    #print(refiq)
    stitched = stitch_profiles([refiq, iq], [qi[n],qf[n]], target_profile_index=0)
    merged_fn = outputpath + 'stitched_all'
    #print('----',stitched)
    #print('----',merged_fn)
    save_iqmod(stitched, merged_fn) 
    # if header type is MANTIDAscii, then uses default sep='\t' and float_format='%.6E'
    ref = 'stitched_all'
    n= n+1

merged = load_iqmod(ref, sep=',', header_type = 'MantidAscii')
save_iqmod(merged, outputpath+'beam_profile_combined_2025B_Aug.txt')





