// Day-ahead scheduling for the 96-period, six-zone SCUC model.
//
// A Plan stores the discrete decisions. The dispatch LP has a bounded
// elastic variable for each balance and reserve row to enable search
// through infeasible commitments. Only plans checked against the original
// MPS can be installed as the incumbent.
//
// After an initial dispatch, the price master supplies generators' and
// loads' alternative trajectories. The main thread explores these using
// fast period-wise LP estimates. The other hardware thread solves the
// coupled day, refines the commitment and branches on storage decisions.
#include "explore.h"

int main(int argc,char **argv) {
    if(argc!=3) return 1;
    const char *deadline=getenv("MEB_CASE_DEADLINE");
    endTime=deadline ? atof(deadline) : now()+300;
    outputPath=argv[2];
    mps.read(argv[1]);
    extract();

    Dispatch dispatch;
    dispatch.make();
    Plan initial;
    initialUnits(initial);
    chooseLoads(initial);
    initialSolve(dispatch,initial);

    initPricing();
    initFaces();
    Master master;
    master.init();
    master.solve(180,16,0);

    Refine worker(dispatch,master.best);
    auto search=make_unique<Explore>(worker,master);
    search->start();
    thread helper([&]{worker.run();});
    search->run(endTime-2.);
    helper.join();
    return 0;
}
