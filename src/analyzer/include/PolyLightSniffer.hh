// -*- C++ -*-
#ifndef POLY_LIGHT_SNIFFER_HH
#define POLY_LIGHT_SNIFFER_HH

#include <map>
#include <mutex>
#include <string>
#include <utility>
#include <vector>

#include <TRootSnifferFull.h>

class TFolder;
class TH1D;
class TH2Poly;
class TH2PolyBin;
class THttpServer;
class TObjLink;
class TVirtualPad;

//______________________________________________________________________________
// THttpServer sniffer serving large TH2Poly maps to JSROOT as light proxies.
//
// TBufferJSON streams every TH2PolyBin with its TGraph, so one TPC pad map
// (5768 pads) costs ~2 s of CPU in the server thread and ~4-7 MB, and every
// monitoring refresh of a canvas repeats it. For each registered TH2Poly the
// sniffer answers with its proxy TH1D (bin contents only, ~26 kB) instead:
//  - the TH2Poly item itself returns the proxy,
//  - a canvas is streamed with each such TH2Poly swapped for its proxy in the
//    pad primitives (restored right after; the C++ canvas is unchanged),
//  - the proxy item with "?polyfull=1" returns the full TH2Poly once, used by
//    web/polylight.mjs as template to rebuild the TH2Poly in the browser.
class PolyLightSniffer : public TRootSnifferFull
{
public:
  explicit PolyLightSniffer(const char* name = "sniff");
  ~PolyLightSniffer() override = default;

  // proxy_item: item path of the proxy, e.g. "/TPCPadMap/TPC_PadADC"
  void AddProxy(TH2Poly* poly, TH1D* proxy, const char* proxy_item);
  // URL of web/polylight.mjs relative to the server root; an ES module,
  // resolved through the import map of the THttpServer page
  void SetScript(const char* url) { m_script = url; }
  // call once all the objects are registered (HttpServer::Begin())
  void Setup(THttpServer* server);

  Bool_t ProduceJson(const std::string& path, const std::string& options,
                     std::string& res) override;

  // held while canvas primitives are swapped; hold it to paint canvases
  static std::mutex& Mutex();

private:
  struct Proxy
  {
    TH2Poly*                 poly = nullptr;
    TH1D*                    h    = nullptr;
    std::string              item;
    std::vector<TH2PolyBin*> bins;
  };
  enum EKind { kPass, kPoly, kProxyItem, kPad };
  struct Target
  {
    EKind    kind = kPass;
    TObject* obj  = nullptr;
    Proxy*   p    = nullptr;
  };

  std::vector<Proxy>            m_proxy;
  std::map<std::string, Target> m_target; // item path -> what it is
  std::string                   m_script;

  Proxy* FindProxy(const TObject* obj);
  const Target& Classify(const std::string& path);
  Bool_t HasProxy(TVirtualPad* pad);
  void   Swap(TVirtualPad* pad,
              std::vector<std::pair<TObjLink*, TObject*>>& saved);
  void   Sync(Proxy& p);
  Bool_t Stream(TObject* obj, const std::string& options, std::string& res);
  void   Collect(TFolder* folder, const std::string& prefix,
                 std::vector<std::pair<std::string, TObject*>>& out);
};

#endif
