// Reproducer for a race in SonicClientBase::finish() between doneWaiting() and resetting holder_.
// The client calls finish() from its own worker thread, like the Triton gRPC callback does in Async mode.
// The input differs per event, so an event whose produce() runs before its result is ready throws.
// The window is narrow, so this branch also adds a usleep(50) right after doneWaiting() in
// SonicClientBase::finish() (diagnostic only). Then
//   cmsRun HeterogeneousCore/SonicCore/test/sonicFinishRace_cfg.py --threads 1 --streams 1
// fails within a few hundred events with a 'SonicFinishRace' exception.
#include "HeterogeneousCore/SonicCore/interface/SonicClient.h"
#include "HeterogeneousCore/SonicCore/interface/SonicEDProducer.h"
#include "DataFormats/TestObjects/interface/ToyProducts.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Utilities/interface/Exception.h"

#include <condition_variable>
#include <deque>
#include <functional>
#include <mutex>
#include <thread>

namespace sonictest {
  class DummyAsyncClient : public SonicClient<int> {
  public:
    DummyAsyncClient(const edm::ParameterSet& params, const std::string& debugName)
        : SonicClient<int>(params, debugName, "DummyAsyncClient"),
          factor_(params.getParameter<int>("factor")),
          worker_([this] { work(); }) {}

    ~DummyAsyncClient() override {
      {
        std::lock_guard lock(mutex_);
        stop_ = true;
      }
      cv_.notify_one();
      worker_.join();
    }

    static void fillPSetDescription(edm::ParameterSetDescription& iDesc) {
      edm::ParameterSetDescription descClient;
      fillBasePSetDescription(descClient);
      descClient.add<int>("factor", 3);
      iDesc.add<edm::ParameterSetDescription>("Client", descClient);
    }

  protected:
    //hand the "inference" to the worker thread, which calls finish() (like an async callback)
    void evaluate() override {
      {
        std::lock_guard lock(mutex_);
        jobs_.push_back([this] {
          this->output_ = this->input_ * factor_;
          this->finish(true);
        });
      }
      cv_.notify_one();
    }

  private:
    void work() {
      while (true) {
        std::function<void()> job;
        {
          std::unique_lock lock(mutex_);
          cv_.wait(lock, [this] { return stop_ or !jobs_.empty(); });
          if (jobs_.empty())
            return;
          job = std::move(jobs_.front());
          jobs_.pop_front();
        }
        job();
      }
    }

    int factor_;
    std::mutex mutex_;
    std::condition_variable cv_;
    std::deque<std::function<void()>> jobs_;
    bool stop_ = false;
    std::thread worker_;
  };

  class SonicDummyAsyncProducer : public SonicEDProducer<DummyAsyncClient> {
  public:
    explicit SonicDummyAsyncProducer(edm::ParameterSet const& cfg)
        : SonicEDProducer<DummyAsyncClient>(cfg),
          factor_(cfg.getParameter<edm::ParameterSet>("Client").getParameter<int>("factor")) {
      putToken_ = produces<edmtest::IntProduct>();
    }

    void acquire(edm::Event const& iEvent, edm::EventSetup const& iSetup, Input& iInput) override {
      iInput = static_cast<int>(iEvent.id().event());
    }

    void produce(edm::Event& iEvent, edm::EventSetup const& iSetup, Output const& iOutput) override {
      const int expected = static_cast<int>(iEvent.id().event()) * factor_;
      if (iOutput != expected)
        throw cms::Exception("SonicFinishRace")
            << "event " << iEvent.id().event() << ": output " << iOutput << ", expected " << expected
            << " (produce() ran before this event's result was ready)";
      iEvent.emplace(putToken_, iOutput);
    }

    static void fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
      edm::ParameterSetDescription desc;
      DummyAsyncClient::fillPSetDescription(desc);
      descriptions.addWithDefaultLabel(desc);
    }

  private:
    int factor_;
    edm::EDPutTokenT<edmtest::IntProduct> putToken_;
  };
}  // namespace sonictest

using sonictest::SonicDummyAsyncProducer;
DEFINE_FWK_MODULE(SonicDummyAsyncProducer);
