# CombinatorialTrackFinder on the IDEA muon system, 4 layers with 50 cm iron between them
# (4L-50cm, MuonSystem_o1_v02 of IDEA_w_CLD_IT, IDEA_4L_50cm of the paper): tracks are found from
# the muon-chamber hits alone (no inner tracker), so muons from decays far from the IP are found too.
#
# Strategy Exhaustive: all k-hit combinations over the layers, inside azimuth roads.
# Settings tuned (2026-12-18) on 4L-50cm samples: single muons 0-200 GeV from the IP, displaced
# single muons (decay length 0-7 m, pointing and non-pointing), HNL -> mu mu in IDEA_w_CLD_IT
# (m = 10-30 GeV) and Z -> b bbar; checked on independent files / events. Against the 4L-50cm
# settings of the paper production: muon efficiency +0.6-0.8 % (prompt), +1-2.5 % (non-pointing
# displaced), +2 % (HNL muons); about 14 % fewer fake tracks in Z -> b bbar
# (study: ctf_study/displaced_tracking_sync).
#
# Stored track states (all EDM4hep convention):
#   AtFirstHit  the fitted helix at the innermost muon hit
#   AtLastHit   the same helix at the outermost muon hit
#   AtIP        the track at its closest approach to the origin: the outer helix is followed
#               back to the solenoid and matched there to a helix in the inner field
#               (IPStateMode = SolenoidCrossing)
# Note: the muon chambers sit in the return field (B < 0), so the sign of omega is MINUS
# the charge of the muon (omega > 0 means clockwise seen from +z).
#
# usage:
#   k4run runMuonSystemTracking.py --inputFile digi.root --outputFile tracks.root --compact <compact> \
#         [--numEvents N] [--genfit]
#   --compact: MUST be the compact the input was digitised with, for example
#              /eos/user/m/maali/HNL/IDEA_w_CLD_IT/compact/IDEA_w_CLD_IT.xml   (IDEA with the CLD tracker)
#              <k4geo overlay>/FCCee/IDEA/compact/IDEA_o1_v03/IDEA_4L_50cm.xml   (paper layout)
#   --genfit:  the found tracks are then fitted with k4RecTracker's GenfitTrackFitter
#              (from the Key4hep stack; output collection MuonSystemGenfitTracks)
from Gaudi.Configuration import INFO
from k4FWCore import ApplicationMgr, IOSvc
from k4FWCore.parseArgs import parser
from Configurables import EventDataSvc, GeoSvc, Gaudi__Monitoring__MessageSvcSink
from Configurables import CombinatorialTrackFinder

parser.add_argument("--inputFile", required=True, help="digitised file with MSTrackerHits")
parser.add_argument("--outputFile", required=True)
parser.add_argument("--compact", required=True, help="geometry compact; MUST be the one the input was digitised with")
parser.add_argument("--numEvents", type=int, default=-1, help="-1 = all events")
parser.add_argument("--genfit", action="store_true", help="also fit the found tracks with GenfitTrackFitter")
args = parser.parse_args()

geoservice = GeoSvc("GeoSvc")
geoservice.detectors = [args.compact]
geoservice.OutputLevel = INFO
geoservice.EnableGeant4Geo = False

finder = CombinatorialTrackFinder("MuonSystemTracking")
finder.OutputLevel = INFO

# -- detector and readout --
finder.DetectorNames = ["Muon-System"]
finder.EncodingStringParameterName = "MuonSystemReadoutID"
finder.RegionFieldName = "type"  # 0 barrel, +1/-1 endcaps
finder.LayerFieldName = "layer"

# -- stored track states --
finder.IPStateMode = "SolenoidCrossing"  # AtIP from the helix matched at the solenoid boundary

# -- Exhaustive: all k-hit combinations over the layers --
finder.Strategy = "Exhaustive"
finder.MinTrackHits = 3
finder.MaxCombinatorialHits = 6  # 4 layers; barrel -> endcap tracks can have more
# circle-fit chi2/ndf cut; loose, because the circle fit has no multiple scattering and low-momentum
# muons scatter a lot in the iron (a tight cut loses them and leaves their hits to fake tracks)
finder.NHitMaxChi2NDF = 100.0
finder.MaxComboPT = 250.0  # GeV; higher-pT combinations only as fallback
finder.SigmaHitDefault = 0.04  # cm, used when a hit has no resolution
finder.OutlierSigma = 2.5  # outlier removal at 2.5 x SigmaHitDefault
finder.MaxOutlierIterations = 10
finder.HitIsolationCut = 0  # off
# no road clusters: the clustering links layers in an order that mixes barrel and endcaps, so with
# hits in several regions some tracks are lost (multi-muon events)
finder.DoHitClustering = False
finder.DoCrowdedLayerHitSelection = False

# road cuts: hits of one track stay in a narrow azimuth window
finder.MaxConsecDeltaPhi = 0.2  # rad, between consecutive layers (0.2 keeps non-pointing displaced muons)
finder.MaxComboPhiSpread = 0.35  # rad, over the whole track
finder.MaxConsecutiveHitDistance = 200.0  # cm
finder.MaxPairHitDistance = 600.0  # cm, allows barrel -> endcap tracks
finder.MaxComboTanLambdaDev = 0.3  # largest deviation of a pair's dip from the median of the combination

# energy-deposit cuts against delta rays and hadronic secondaries
finder.MaxHitEdepKeV = 10  # hits above 10 keV are not used
# all hits of a layer are tried (at high occupancy, e.g. beam-induced background, set 10:
# the 10 hits with the best energy-deposit score)
finder.MaxHitsPerCompositeID = 0
finder.EdepScoreWeight = 1.0  # weight of the energy-deposit score in the ranking
finder.EdepNormKeV = 1.0  # energy-deposit deviation (keV) worth one chi2/ndf unit in the ranking

# stricter cuts for a track next to an accepted one (delta-ray shadows)
finder.NeighbourTrackMaxDist = 10.0  # cm
finder.NeighbourTrackMinHits = 4
finder.NeighbourTrackMaxChi2NDF = 3.0

# -- collections --
finder.InputHitCollection = ["MSTrackerHits"]
finder.InputRecoSimLinkCollection = ["MSTrackerHitRelations"]
finder.OutputTrackCollection = ["MuonSystemTracks"]
finder.OutputHitCollection = ["MuonSystemTrackHits"]
finder.OutputRecoSimLinkCollection = ["MuonSystemTrackHitSimLinks"]

algorithms = [finder]

# -- optional: Kalman fit of the found tracks with GenfitTrackFitter --
if args.genfit:
    from Configurables import GenfitTrackFitter

    fitter = GenfitTrackFitter("MuonSystemGenfitTrackFitter")
    fitter.InputTracks = ["MuonSystemTracks"]
    fitter.OutputFittedTracks = ["MuonSystemGenfitTracks"]
    fitter.OutputFittedTracksWithFilteredHits = ["MuonSystemGenfitTracksWithFilteredHits"]
    fitter.OutputFittedHits = ["MuonSystemGenfitHits"]
    fitter.ParticleHypothesisList = [13]  # muons
    fitter.RunSingleEvaluation = True
    fitter.InitializationType = 1
    fitter.ListOfTypesToSkip = []  # fit every track type
    fitter.RunCalorimeterExtrapolation = False  # the tracks are already outside the calorimeter
    fitter.OutputLevel = INFO
    algorithms.append(fitter)

iosvc = IOSvc()
iosvc.Input = args.inputFile
iosvc.Output = args.outputFile

ApplicationMgr(
    TopAlg=algorithms,
    EvtSel="NONE",
    EvtMax=args.numEvents,
    # MessageSvcSink prints the run statistics (counters) of the algorithms at the end of the job
    ExtSvc=[EventDataSvc("EventDataSvc"), Gaudi__Monitoring__MessageSvcSink()],
    OutputLevel=INFO,
)
