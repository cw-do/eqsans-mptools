import mantid
from mantid.simpleapi import *
#from reduction_workflow.instruments.sans.sns_command_interface import *
config = ConfigService.Instance()
config['instrumentName']='EQSANS'
#from drtsans.load import load_events
from drtsans.tof.eqsans.correct_frame import convert_to_wavelength
#from drtsans.tof.eqsans.reduce import load_w
#from drtsans.tof.eqsans.load import load_events

####  load_w
# load_w was last used in v.1.12
# code was copied from the v.1.12
# ideally, this load_w shoul be updated and replaced by newer code, load_events
#
#from mantid.simpleapi import mtd, LoadEventNexus
from mantid.kernel import amend_config
from drtsans import geometry
from drtsans.tof.eqsans import geometry as e_geometry, correct_frame
def load_w(run, low_tof_clip=0, high_tof_clip=0, dw=0.1, data_dir=None, output_workspace=None):
    r"""
    Load a run, correct the TOF frame, and convert to wavelength

    Parameters
    ----------
    run: str
        Run number or filename. Passed onto Mantid's `Load` algorithm
    low_tof_clip: float
        Lower TOF clipping
    high_tof_clip: float
        Upper TOF clipping
    data_dir: str, list
        Additional one or more data search directories
    dw: float
        Wavelength bin width

    Returns
    -------
    MatrixWorkspace
    """
    if output_workspace is None:
        output_workspace = mtd.unique_hidden_name()  # unique hidden name

    with amend_config(data_dir=data_dir, **{"instrumentName": "EQSANS"}):
        LoadEventNexus(Filename=run, OutputWorkspace=output_workspace)
        e_geometry.translate_detector_by_z(output_workspace)  # inplace
        correct_frame.correct_detector_frame(output_workspace)
        sdd = geometry.source_detector_distance(output_workspace, unit="m")
        bands = correct_frame.transmitted_bands_clipped(
            output_workspace, sdd, low_tof_clip, high_tof_clip, interior_clip=True
        )
        correct_frame.convert_to_wavelength(output_workspace, bands, dw, events=False)
        correct_frame.log_tof_structure(output_workspace, low_tof_clip, high_tof_clip, interior_clip=True)
        return mtd[output_workspace]
#############        



Load(Filename=r'./flux_mask.nxs',OutputWorkspace="flux_mask_circle")
masked_ws, masked_list = ExtractMask("flux_mask_circle")

path = "/SNS/EQSANS/shared/NeXusFiles/EQSANS/2025B_mp/flux_4m/"
runnum = list(range(167649, 167661))
runlist = [str(s) for s in runnum]
WL_list = ['0o5a', '1a', '2.5a', '4a', '6a', '8a', '10a', '12a', '14a', '15a', '16a', '18a']

wksname_base = "beamprofile_2025b_"

n = 0
for run in runlist:
    WL = WL_list[n]
    wksname = wksname_base + WL
    wksname_scaled = wksname_base + 'scaled_' + WL
    #EQSANSLoad(Filename=r'/SNS/EQSANS/IPTS-33626/nexus/EQSANS_'+run+'.nxs.h5',OutputWorkspace="trans_"+WL)
    # EQSANSLoad doesn't work well with the new data...

    ws = load_w(run = 'EQSANS_'+run, output_workspace = "trans_"+WL)

    print(run, '... loaded')
    MaskDetectors(Workspace='trans_'+WL, MaskedWorkspace='masked_ws')
    
    SumSpectra("trans_"+WL,OutputWorkspace=wksname)
    
    workspace = "trans_"+WL
    if True:
            proton_charge = mtd[workspace].getRun()["proton_charge"].getStatistics().mean
            #GN: this is actually proton charge per pulse in units of pC, thus the equations below
            duration = mtd[workspace].getRun()["proton_charge"].getStatistics().duration
            frequency = mtd[workspace].getRun()["frequency"].getStatistics().mean
            acc_current = 1.0e-12 * proton_charge * duration * frequency
            print(WL, acc_current, duration)
            print(WL, acc_current)
            Scale(InputWorkspace=wksname, OutputWorkspace="beam_profile_scaled_"+WL, Factor=1.0/acc_current, Operation="Multiply")
            SaveAscii("beam_profile_scaled_"+WL, path+wksname_scaled+".txt")
    n+=1
    del ws
'''

n=5
run = runlist[n]
WL = WL_list[n]
wksname = wksname_base + WL
wksname_scaled = wksname_base + 'scaled_' + WL
#EQSANSLoad(Filename=r'/SNS/EQSANS/IPTS-31849/nexus/EQSANS_'+run+'.nxs.h5',OutputWorkspace="trans_"+WL)
ws = load_events(run='EQSANS_'+run, output_workspace = "trans_"+WL)
print(run, '... loaded')
ws = convert_to_wavelength(ws)

#MaskDetectors(Workspace='trans_'+WL, MaskedWorkspace='masked_ws')

SumSpectra("trans_"+WL,OutputWorkspace=wksname)

workspace = "trans_"+WL
if True:
        proton_charge = mtd[workspace].getRun()["proton_charge"].getStatistics().mean
        duration = mtd[workspace].getRun()["proton_charge"].getStatistics().duration
        frequency = mtd[workspace].getRun()["frequency"].getStatistics().mean
        acc_current = 1 #1.0e-12 * proton_charge * duration * frequency
        print(WL, acc_current, duration)
        SaveAscii(wksname, path+'beforeScaled.txt')
        Scale(InputWorkspace=wksname, OutputWorkspace="beam_profile_scaled_"+WL, Factor=1.0/acc_current, Operation="Multiply")

        SaveAscii("beam_profile_scaled_"+WL, path+wksname_scaled+".txt")
'''


