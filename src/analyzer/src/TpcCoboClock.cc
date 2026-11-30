// -*- C++ -*-

#include "TpcCoboClock.hh"

#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include <TCanvas.h>
#include <TH2.h>
#include <TList.h>
#include <TMath.h>

#include "ConfMan.hh"
#include "DCAnalyzer.hh"
#include "DetectorID.hh"
#include "HistHelper.hh"
#include "HistMaker.hh"
#include "K18Tracking.hh"
#include "ThreeVector.hh"
#include "TpcPadHelper.hh"
#include "UserParamMan.hh"

#include <UnpackerManager.hh>

namespace
{
using hddaq::unpacker::GUnpacker;
const auto& gUnpacker = GUnpacker::get_instance();
const auto& gUser     = UserParamMan::GetInstance();
const auto& gTpcPad   = TpcPadHelper::GetInstance();

const Int_t NumOfCoBo = 8;

// COBO clock time [ns] = (tdc - offset)*gain (offline HodoParam_tpchit_test)
const Double_t kClockTdcOffset = 1.541e6;
const Double_t kClockTdcGain   = -9.765625e-4;

// pad hit selection
const Double_t kMinDe   = 100.;  // max ADC - pedestal
const Double_t kMaxDx   = 20.;   // |pad x - RK x| [mm] (offline MAX_RESIDUAL)
const Int_t    kMinTb   = 25;    // TimeBucketTPC (online UserParam)
const Int_t    kMaxTb   = 155;
// RK end plane, HypTPC local [mm] (beyond the last pad row)
const Double_t kZEnd    = 300.;

// histogram ranges
const Int_t    kNbinClk = 320;
const Double_t kClkMin  = -110., kClkMax = 50.;  // [ns]
const Int_t    kNbinRes = 80;
const Double_t kResMax  = 20.;                    // [mm]

// TPCPRM per pad (index = pad id 0-origin)
struct PadParam { Double_t t0, tg, y0, vd; };
std::vector<PadParam> g_pad;
// CoBo phase shift: cclk = clk + p0*Freq((clk - p1)/p2)
struct CoboParam { Bool_t ok; Double_t p0, p1, p2; };
CoboParam g_cobo[NumOfCoBo] = {};
Bool_t g_cobo_ok = false;

struct PadHit { Int_t layer, row, pad; Double_t tb; };
std::vector<PadHit> g_hits;

//_____________________________________________________________________________
// offline tpc::GetCoBoId
Int_t
CoBoId(Int_t layer, Int_t row)
{
  switch(layer){
  case 4: return (60 <= row && row <= 99)  ? 1 : 0;
  case 5: return (72 <= row && row <= 119) ? 1 : 0;
  default: return layer/4;
  }
}

//_____________________________________________________________________________
Double_t
PhaseShift(const CoboParam& c, Double_t clk)
{
  return clk + c.p0*TMath::Freq((clk - c.p1)/c.p2);
}

//_____________________________________________________________________________
// earliest COBO clock time in the COBO_TDC window, NaN without a hit
// (offline UserTPCHit: GetArrayTime().at(0))
void
ReadClock(Double_t clk[NumOfCoBo])
{
  static const Int_t k_device = gUnpacker.get_device_id("COBO");
  static const Int_t k_tdc    = gUnpacker.get_data_id("COBO", "leading");
  static const Double_t tdc_min = gUser.GetParameter("COBO_TDC", 0);
  static const Double_t tdc_max = gUser.GetParameter("COBO_TDC", 1);
  for(Int_t seg=0; seg<NumOfCoBo; ++seg){
    clk[seg] = TMath::QuietNaN();
    const Int_t n = gUnpacker.get_entries(k_device, 0, seg, 0, k_tdc);
    for(Int_t m=0; m<n; ++m){
      const Double_t tdc = gUnpacker.get(k_device, 0, seg, 0, k_tdc, m);
      if(tdc < tdc_min || tdc_max < tdc) continue;
      const Double_t t = (tdc - kClockTdcOffset)*kClockTdcGain;
      if(!std::isfinite(clk[seg]) || t < clk[seg]) clk[seg] = t;
    }
  }
}

//_____________________________________________________________________________
// RK y and x at z (linear between the 10 mm RK steps), false outside
Bool_t
TrackAt(const std::vector<ThreeVector>& pts, Double_t z,
        Double_t& x, Double_t& y)
{
  for(std::size_t j=1; j<pts.size(); ++j){
    const auto& a = pts[j-1];
    const auto& b = pts[j];
    if(a.z() <= z && z <= b.z() && b.z() > a.z()){
      const Double_t f = (z - a.z())/(b.z() - a.z());
      x = a.x() + f*(b.x() - a.x());
      y = a.y() + f*(b.y() - a.y());
      return true;
    }
  }
  return false;
}

Int_t
HistId(Int_t ch)
{
  return HistMaker::getSequentialID(kTPC, 9, kResid, ch);
}

}

namespace tpcclk
{
//_____________________________________________________________________________
void
Initialize(const std::string& tpcprm_file)
{
  g_pad.assign(NumOfPadTPC, {84., 80., -1289.74909055, 0.055});
  g_cobo_ok = false;
  for(auto& c : g_cobo) c = {false, 0., 0., 1.};
  if(tpcprm_file.empty()){
    std::cout << "#D tpcclk::Initialize() no TPCPRM in the conf:"
              << " typical time/Y parameters, no CoBo phase correction"
              << std::endl;
    return;
  }
  std::ifstream ifs(tpcprm_file);
  if(!ifs.good()){
    std::cerr << "#W tpcclk::Initialize() cannot open " << tpcprm_file
              << std::endl;
    return;
  }
  Int_t n_t = 0, n_y = 0, n_c = 0;
  std::string line;
  while(std::getline(ifs, line)){
    if(line.empty() || line[0] == '#') continue;
    std::istringstream iss(line);
    Int_t layer, row, aty;
    Double_t p0, p1, p2 = 1.;
    if(!(iss >> layer >> row >> aty >> p0 >> p1)) continue;
    iss >> p2;
    if(aty == 3){
      if(0 <= layer && layer < NumOfCoBo){
        g_cobo[layer] = {true, p0, p1, p2};
        ++n_c;
      }
      continue;
    }
    if(aty != 1 && aty != 2) continue;
    if(layer < 0 || layer >= NumOfLayersTPC) continue;
    const Int_t pad = gTpcPad.GetPadId(layer, row);
    if(pad < 0 || pad >= NumOfPadTPC) continue;
    if(aty == 1){ g_pad[pad].t0 = p0; g_pad[pad].tg = p1; ++n_t; }
    else        { g_pad[pad].y0 = p0; g_pad[pad].vd = p1; ++n_y; }
  }
  g_cobo_ok = (n_c == NumOfCoBo);
  std::cout << "#D tpcclk::Initialize() " << tpcprm_file << " : TDC " << n_t
            << ", Y " << n_y << ", CoBo " << n_c << " entries" << std::endl;
}

//_____________________________________________________________________________
TList*
CreateHists()
{
  auto& gHist = HistMaker::getInstance();
  TList* top = new TList;
  top->SetName("TPC_CoBoClock");
  for(Int_t c=0; c<NumOfCoBo; ++c){
    top->Add(gHist.createTH2(HistMaker::getUniqueID(kTPC, 9, kResid, c+1),
                             Form("TPC_ResY_vs_Clock_CoBo%d_Raw", c),
                             kNbinClk, kClkMin, kClkMax,
                             kNbinRes, -kResMax, kResMax,
                             "Clock Time [ns]", "Hit Y - RK Y [mm]"));
  }
  for(Int_t c=0; c<NumOfCoBo; ++c){
    top->Add(gHist.createTH2(HistMaker::getUniqueID(kTPC, 9, kResid, c+11),
                             Form("TPC_ResY_vs_Clock_CoBo%d_Corr", c),
                             kNbinClk, kClkMin, kClkMax,
                             kNbinRes, -kResMax, kResMax,
                             "Clock Time [ns]", "Hit Y - RK Y [mm]"));
  }
  top->Add(gHist.createTH2(HistMaker::getUniqueID(kTPC, 9, kResid, 21),
                           "TPC_CoBo_ClockTime",
                           kNbinClk, kClkMin, kClkMax, NumOfCoBo, -0.5,
                           NumOfCoBo - 0.5, "Clock Time [ns]", "CoBo"));
  top->Add(gHist.createTH2(HistMaker::getUniqueID(kTPC, 9, kResid, 22),
                           "TPC_ResX_vs_Layer",
                           NumOfLayersTPC, -0.5, NumOfLayersTPC - 0.5,
                           100, -50., 50., "Layer", "Pad X - RK X [mm]"));
  top->Add(gHist.createTH2(HistMaker::getUniqueID(kTPC, 9, kResid, 23),
                           "TPC_ResY_vs_Layer",
                           NumOfLayersTPC, -0.5, NumOfLayersTPC - 0.5,
                           kNbinRes, -kResMax, kResMax,
                           "Layer", "Hit Y - RK Y [mm]"));
  return top;
}

//_____________________________________________________________________________
TCanvas*
Canvas()
{
  auto c1 = new TCanvas("TPCCoBoClock", "TPCCoBoClock");
  c1->Divide(4, 5);
  for(Int_t i=0; i<2*NumOfCoBo; ++i){
    c1->cd(i+1);
    const Int_t ch = (i < NumOfCoBo) ? i+1 : i - NumOfCoBo + 11;
    if(auto h = GHist::get(HistMaker::getUniqueID(kTPC, 9, kResid, ch)))
      h->Draw("colz");
  }
  for(Int_t i=0; i<3; ++i){
    c1->cd(2*NumOfCoBo + i + 1);
    if(auto h = GHist::get(HistMaker::getUniqueID(kTPC, 9, kResid, 21+i)))
      h->Draw("colz");
  }
  return c1;
}

//_____________________________________________________________________________
void
ClearHits()
{
  g_hits.clear();
}

//_____________________________________________________________________________
void
AddHit(Int_t layer, Int_t row, Int_t pad,
       const std::vector<Double_t>& fadc, Double_t pedestal)
{
  if(pad < 0 || pad >= NumOfPadTPC) return;
  const Int_t n = fadc.size();
  Int_t imax = -1;
  for(Int_t i=TMath::Max(kMinTb, 1); i<TMath::Min(kMaxTb + 1, n - 1); ++i)
    if(imax < 0 || fadc[i] > fadc[imax]) imax = i;
  if(imax < 0) return;
  const Double_t a0 = fadc[imax] - pedestal;
  if(a0 < kMinDe) return;
  const Double_t am = fadc[imax-1] - pedestal;
  const Double_t ap = fadc[imax+1] - pedestal;
  // sub-bucket peak: Gaussian 3-point, parabola if a side is <= 0
  Double_t d = 0.;
  if(am > 0. && ap > 0.){
    const Double_t lm = std::log(am), l0 = std::log(a0), lp = std::log(ap);
    const Double_t den = lm - 2.*l0 + lp;
    if(den < 0.) d = 0.5*(lm - lp)/den;
  } else {
    const Double_t den = am - 2.*a0 + ap;
    if(den < 0.) d = 0.5*(am - ap)/den;
  }
  if(TMath::Abs(d) > 0.5) d = 0.;
  // + 0.5: the offline fit histogram has time bucket i in [i, i+1)
  g_hits.push_back({layer, row, pad, imax + 0.5 + d});
}

//_____________________________________________________________________________
void
Fill(const DCAnalyzer& dcAna, std::vector<TH1*>& hptr_array)
{
  Double_t clk[NumOfCoBo];
  ReadClock(clk);
  static const Int_t clk_id = HistId(21);
  for(Int_t c=0; c<NumOfCoBo; ++c)
    if(std::isfinite(clk[c])) hptr_array[clk_id]->Fill(clk[c], c);

  if(g_hits.empty()) return;
  // single beam track only: hits of other beam particles do not mix in
  const auto tracks = k18::FitBeamTracks(dcAna);
  if(tracks.size() != 1) return;
  std::vector<ThreeVector> pts;
  if(!k18::TraceBeam(tracks[0], kZEnd, pts)) return;

  static const Int_t resx_id = HistId(22);
  static const Int_t resy_id = HistId(23);
  for(const auto& h : g_hits){
    const TVector3 p = gTpcPad.GetPoint(h.pad);
    Double_t x_rk, y_rk;
    if(!TrackAt(pts, p.Z(), x_rk, y_rk)) continue;
    const Double_t dx = p.X() - x_rk;
    hptr_array[resx_id]->Fill(h.layer, dx);
    if(TMath::Abs(dx) > kMaxDx) continue;
    const Int_t cobo = CoBoId(h.layer, h.row);
    if(cobo < 0 || cobo >= NumOfCoBo || !std::isfinite(clk[cobo])) continue;
    const auto& pp = g_pad[h.pad];
    const Double_t ct = (h.tb - pp.t0)*pp.tg;
    const Double_t y_raw = (ct + clk[cobo] - pp.y0)*pp.vd;
    hptr_array[HistId(cobo+1)]->Fill(clk[cobo], y_raw - y_rk);
    if(g_cobo_ok && g_cobo[cobo].ok){
      const Double_t y_corr = (ct + PhaseShift(g_cobo[cobo], clk[cobo])
                               - pp.y0)*pp.vd;
      hptr_array[HistId(cobo+11)]->Fill(clk[cobo], y_corr - y_rk);
      hptr_array[resy_id]->Fill(h.layer, y_corr - y_rk);
    } else {
      hptr_array[resy_id]->Fill(h.layer, y_raw - y_rk);
    }
  }
}

}

//_____________________________________________________________________________
void
ConfMan::initializeTpcCoboClock()
{
  tpcclk::Initialize(name_file_["TPCPRM:"]);
}
