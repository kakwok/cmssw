import FWCore.ParameterSet.Config as cms
from argparse import ArgumentParser, ArgumentDefaultsHelpFormatter

parser = ArgumentParser(formatter_class=ArgumentDefaultsHelpFormatter)
parser.add_argument("--threads", type=int, default=4, help="number of threads")
parser.add_argument("--streams", type=int, default=4, help="number of streams")
parser.add_argument("--maxEvents", type=int, default=10000, help="number of events")
options = parser.parse_args()

process = cms.Process("Test")
process.source = cms.Source("EmptySource")
process.maxEvents.input = options.maxEvents
process.options.numberOfThreads = options.threads
process.options.numberOfStreams = options.streams

process.dummyAsync = cms.EDProducer("SonicDummyAsyncProducer",
    Client = cms.PSet(
        mode = cms.string("Async"),
        factor = cms.int32(3),
        allowedTries = cms.untracked.uint32(0),
    ),
)

process.p = cms.Path(process.dummyAsync)
