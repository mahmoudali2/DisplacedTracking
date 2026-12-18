# CombinatorialTrackFinder on the CLD silicon tracker: vertex detector, inner and outer trackers
# (barrel + disks), which share the GlobalTrackerReadoutID readout. k4FWCore's CollectionMerger
# first combines their hit and reco->sim link collections, so a track crossing several
# subdetectors is found as one track.
#
# Strategy SeedAndExtend: seeds of 4, then 3 hits on any run of layers (displaced tracks too),
# the best seeds first, extended along their helix in both directions.
# Settings tuned (2026-12-18) on IDEA_w_CLD_IT samples (IDEA with the CLD tracker): HNL -> mu mu
# (m = 10-30 GeV), single muons from the IP and from R = 300-800 mm, b-bbar / c-cbar / tau-tau events;
# checked on independent files. Against the k4RecTracker test values (MaxPairHitDistance 100,
# MinComboPT 1.0, kink cuts 40/9/5, ShadowHitWindow 0.1): more displaced muons found
# (R = 500 mm 0.967 -> 0.983) and fewer fakes + duplicates, with the same number of real particles
# found in b-bbar / c-cbar (study: ctf_study/displaced_tracking_sync).
#
# usage:
#   k4run runGlobalTrackerTracking.py --inputFile digi.root --outputFile tracks.root --compact <compact>
#   k4run runGlobalTrackerTracking.py --inputFile sim.root --outputFile tracks.root --compact <compact> --digitise
#     --compact: MUST be the compact the input was simulated with, for example
#                $K4GEO/FCCee/CLD/compact/CLD_o2_v07/CLD_o2_v07.xml                (CLD)
#                /eos/user/m/maali/HNL/IDEA_w_CLD_IT/compact/IDEA_w_CLD_IT.xml      (IDEA with the CLD tracker)
#     --digitise: the input holds simulated hits (ddsim output); digitise them first with the
#                 CLD reconstruction settings (Gaussian smearing on the sensor planes)
from Gaudi.Configuration import INFO
from k4FWCore import ApplicationMgr, IOSvc
from k4FWCore.parseArgs import parser
from Configurables import EventDataSvc, GeoSvc, Gaudi__Monitoring__MessageSvcSink
from Configurables import CollectionMerger, CombinatorialTrackFinder

parser.add_argument("--inputFile", required=True, help="digitised (or, with --digitise, simulated) events")
parser.add_argument("--outputFile", required=True)
parser.add_argument("--compact", required=True, help="geometry compact; MUST be the one the input was simulated with")
parser.add_argument("--numEvents", type=int, default=-1, help="-1 = all events")
parser.add_argument("--digitise", action="store_true", help="digitise the simulated tracker hits first")
args = parser.parse_args()

geoservice = GeoSvc("GeoSvc")
geoservice.detectors = [args.compact]
geoservice.OutputLevel = INFO
geoservice.EnableGeant4Geo = False

algorithms = []
# MessageSvcSink prints the run statistics (counters) of the algorithms at the end of the job
services = [EventDataSvc("EventDataSvc"), Gaudi__Monitoring__MessageSvcSink()]

# -- the six hit collections of the CLD tracker --
# (subdetector, resolution u per layer, resolution v per layer (mm), simulated hits, links, digitised hits)
# the resolutions are those of the CLD reconstruction (CLDConfig TrackingDigi.py), used with --digitise
digitisers = [
    ("Vertex", [0.003] * 6, [0.003] * 6, "VertexBarrelCollection", "VXDTrackerHitRelations", "VXDTrackerHits"),
    ("Vertex", [0.003] * 6, [0.003] * 6, "VertexEndcapCollection", "VXDEndcapTrackerHitRelations", "VXDEndcapTrackerHits"),
    ("InnerTrackers", [0.007], [0.09], "InnerTrackerBarrelCollection", "InnerTrackerBarrelHitsRelations", "ITrackerHits"),
    ("InnerTrackers", [0.005] + [0.007] * 6, [0.005] + [0.09] * 6, "InnerTrackerEndcapCollection",
     "InnerTrackerEndcapHitsRelations", "ITrackerEndcapHits"),
    ("OuterTrackers", [0.007] * 3, [0.09] * 3, "OuterTrackerBarrelCollection", "OuterTrackerBarrelHitsRelations", "OTrackerHits"),
    ("OuterTrackers", [0.007] * 5, [0.09] * 5, "OuterTrackerEndcapCollection", "OuterTrackerEndcapHitsRelations",
     "OTrackerEndcapHits"),
]
if args.digitise:
    from Configurables import DDPlanarDigi, RndmGenSvc, UniqueIDGenSvc

    # the digitisers draw random numbers per event
    services += [UniqueIDGenSvc("uidSvc"), RndmGenSvc()]
    for subdetector, resolution_u, resolution_v, sim_hits, links, digis in digitisers:
        digitiser = DDPlanarDigi(digis + "Digitiser")
        digitiser.SubDetectorName = subdetector
        digitiser.IsStrip = False
        digitiser.ResolutionU = resolution_u
        digitiser.ResolutionV = resolution_v
        digitiser.SimTrackHitCollectionName = [sim_hits]
        digitiser.SimTrkHitRelCollection = [links]
        digitiser.TrackerHitCollectionName = [digis]
        algorithms.append(digitiser)

# -- all tracker hits in one collection --
merge_hits = CollectionMerger("MergeGlobalTrackerHits")
merge_hits.InputCollections = [entry[5] for entry in digitisers]
merge_hits.OutputCollection = "GlobalTrackerHits"
algorithms.append(merge_hits)
merge_links = CollectionMerger("MergeGlobalTrackerHitSimLinks")
merge_links.InputCollections = [entry[4] for entry in digitisers]
merge_links.OutputCollection = "GlobalTrackerHitSimLinks"
algorithms.append(merge_links)

finder = CombinatorialTrackFinder("GlobalTrackerTracking")
finder.OutputLevel = INFO

# -- detector and readout --
finder.DetectorNames = ["Vertex", "InnerTrackers", "OuterTrackers"]
finder.EncodingStringParameterName = "GlobalTrackerReadoutID"
finder.RegionFieldName = "side"  # barrel / endcap field of this readout
finder.LayerFieldName = "layer"

# -- stored track states: the fitted helix AtFirstHit and AtLastHit, plus AtIP --
finder.IPStateMode = "Helix"  # uniform field: the same helix at its closest approach to the origin

# -- hits --
finder.SigmaHitDefault = 0.0003  # cm; the per-hit du/dv of the digitiser are used when present
finder.MaxHitEdepKeV = 0  # no energy-deposit filter: silicon hits deposit more than the muon-system 10 keV

# -- SeedAndExtend --
finder.Strategy = "SeedAndExtend"
finder.SeedLayerPolicy = "consecutive"  # seeds on any run of layers (displaced tracks), extended both ways
# cm, largest distance between consecutive seed hits; 120 (not 100) keeps muons from decays at
# R ~ 0.5-1 m, whose hits are far apart in the outer tracker
finder.MaxPairHitDistance = 120.0
finder.MinTrackHits = 3
finder.ShortTrackMaxHits = 4  # tracks with <= 4 hits: at most one hole and pT >= MinComboPT
finder.MinComboPT = 1.25  # GeV, minimum pT of short tracks (random low-pT triplets)
finder.KinkMaxChi2Triplet = 40.0  # a hit is attached below this triplet kink chi2
finder.SeedKinkMaxChi2NDF = 4.0  # seeds are kept below this kink chi2/ndf
finder.TrackKinkMaxChi2NDF = 8.0  # tracks are kept below this kink chi2/ndf
finder.MaxCandidatesPerLayer = 3  # hits tried per crossed layer, nearest first
# cm, overlapping-sensor double hits this close are claimed by the track (so they cannot seed a
# duplicate). 0.2 instead of 0.1: about 7 % fewer fake + duplicate tracks in b-bbar / c-cbar, but
# tracks in jets keep 2-3 % fewer hits (muon tracks of the signal samples are not changed);
# use 0.1 when the hit count of hadron tracks matters more (vertexing, flavour tagging)
finder.ShadowHitWindow = 0.2

# -- collections --
finder.InputHitCollection = ["GlobalTrackerHits"]
finder.InputRecoSimLinkCollection = ["GlobalTrackerHitSimLinks"]
finder.OutputTrackCollection = ["GlobalTrackerTracks"]
finder.OutputHitCollection = ["GlobalTrackerTrackHits"]
finder.OutputRecoSimLinkCollection = ["GlobalTrackerTrackHitSimLinks"]
algorithms.append(finder)

iosvc = IOSvc()
iosvc.Input = args.inputFile
iosvc.Output = args.outputFile

ApplicationMgr(TopAlg=algorithms, EvtSel="NONE", EvtMax=args.numEvents, ExtSvc=services, OutputLevel=INFO)
