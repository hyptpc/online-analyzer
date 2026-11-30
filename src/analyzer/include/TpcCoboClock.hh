// -*- C++ -*-

#ifndef TPC_COBO_CLOCK_HH
#define TPC_COBO_CLOCK_HH

#include <string>
#include <vector>

#include <Rtypes.h>

class DCAnalyzer;
class TCanvas;
class TH1;
class TList;

//_____________________________________________________________________________
// CoBo clock phase check (online version of the offline
// TPCEventAnalyzer::FillCoBoClockTime, ...ResY_vs_ClockTime_CoBo#):
// TPC pad hit y (drift time) - RK beam y at the pad z, vs the CoBo clock time
// time (COBO TDC), per CoBo.
//  - pad hit time: FADC peak with a 3-point sub-bucket interpolation
//    (no pulse fit, no TPCPOS correction, hit level only)
//  - y: offline TPCPRM, ct = (tb - p0)*p1 (+ clock), y = (ct - p0)*p1
//    (per pad), conf key "TPCPRM:" (optional; without it the typical
//    values ct = (tb - 84)*80, y = (ct + 1289.75)*0.055 are used)
//  - clock: earliest COBO leading in the COBO_TDC window,
//    (tdc - 1.541e6)*(-9.765625e-4) ns (offline HodoParam_tpchit_test)
//  - y from ct + clock without the CoBo phase step (offline "RawClock"):
//    the 80 ns phase step shows up as a ~4.4 mm residual step
namespace tpcclk
{
// call in process_begin after the TPC pad helper and DCGEO
// (ConfMan::initializeTpcCoboClock() passes the conf key "TPCPRM:")
void Initialize(const std::string& tpcprm_file);
TList* CreateHists();
TCanvas* Canvas();
// call once per event before the TPC pad loop
void ClearHits();
// a TPC pad with a signal: FADC samples (all time buckets), pedestal
void AddHit(Int_t layer, Int_t row, Int_t pad,
            const std::vector<Double_t>& fadc, Double_t pedestal);
// call after TrackSearchBcIn() and TrackSearchBcOut()
void Fill(const DCAnalyzer& dcAna, std::vector<TH1*>& hptr_array);
}

#endif
