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

   
fn = '/SNS/EQSANS/shared/mp_tools/2025A_flux/beamprofile_2025a_scaled_10a_4m_single.txt'
iq= load_iq(fn, sep=',', header_type ='MantidAscii') # header_type = ['MantidAscii' or 'Pandas']
fn_out = '/SNS/EQSANS/shared/mp_tools/2025A_flux/beamprofile_2025a_scaled_10a_4m_single_formatted.txt'
save_iqmod(iq, fn_out) 



