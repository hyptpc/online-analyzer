// -*- C++ -*-

#include "PolyLightSniffer.hh"

#include <iostream>
#include <sstream>

#include <TBufferJSON.h>
#include <TFolder.h>
#include <TH1D.h>
#include <TH2Poly.h>
#include <THttpServer.h>
#include <TList.h>
#include <TUrl.h>
#include <TVirtualPad.h>

namespace
{
const char* kAfterRequest = "polyLightAfterRequest"; // web/polylight.mjs

//_____________________________________________________________________________
std::string
Normalize(const std::string& path)
{
  std::string s = path;
  while(!s.empty() && s.front() == '/') s.erase(0, 1);
  while(!s.empty() && s.back() == '/') s.pop_back();
  return s;
}
}

//_____________________________________________________________________________
PolyLightSniffer::PolyLightSniffer(const char* name)
  : TRootSnifferFull(name)
{
}

//_____________________________________________________________________________
std::mutex&
PolyLightSniffer::Mutex()
{
  static std::mutex m;
  return m;
}

//_____________________________________________________________________________
void
PolyLightSniffer::AddProxy(TH2Poly* poly, TH1D* proxy, const char* proxy_item)
{
  if(!poly || !proxy || !poly->GetBins()) return;
  Proxy p;
  p.poly = poly;
  p.h    = proxy;
  p.item = Normalize(proxy_item);
  for(auto obj : *poly->GetBins())
    p.bins.push_back(static_cast<TH2PolyBin*>(obj));
  if(proxy->GetNbinsX() != (Int_t)p.bins.size()){
    std::cerr << "#W PolyLightSniffer::AddProxy() " << proxy->GetName()
              << " has " << proxy->GetNbinsX() << " bins for "
              << p.bins.size() << " TH2Poly bins, ignored" << std::endl;
    return;
  }
  m_proxy.push_back(p);
  m_target.clear(); // Target::p points into m_proxy
}

//_____________________________________________________________________________
PolyLightSniffer::Proxy*
PolyLightSniffer::FindProxy(const TObject* obj)
{
  if(!obj) return nullptr;
  for(auto& p : m_proxy)
    if(p.poly == obj || p.h == obj) return &p;
  return nullptr;
}

//_____________________________________________________________________________
Bool_t
PolyLightSniffer::HasProxy(TVirtualPad* pad)
{
  if(!pad || !pad->GetListOfPrimitives()) return kFALSE;
  for(auto obj : *pad->GetListOfPrimitives()){
    if(auto sub = dynamic_cast<TVirtualPad*>(obj)){
      if(HasProxy(sub)) return kTRUE;
    }else if(auto p = FindProxy(obj)){
      if(p->poly == obj) return kTRUE;
    }
  }
  return kFALSE;
}

//_____________________________________________________________________________
// item paths are fixed once registered: the lookup is done once per path
const PolyLightSniffer::Target&
PolyLightSniffer::Classify(const std::string& path)
{
  const std::string key = Normalize(path);
  auto itr = m_target.find(key);
  if(itr != m_target.end()) return itr->second;

  Target t;
  TObject* obj = key.empty() ? nullptr : FindTObjectInHierarchy(key.c_str());
  if(auto p = FindProxy(obj)){
    t.kind = (obj == p->poly) ? kPoly : kProxyItem;
    t.obj  = obj;
    t.p    = p;
  }else if(auto pad = dynamic_cast<TVirtualPad*>(obj)){
    if(HasProxy(pad)){
      t.kind = kPad;
      t.obj  = obj;
    }
  }
  return m_target[key] = t;
}

//_____________________________________________________________________________
void
PolyLightSniffer::Sync(Proxy& p)
{
  Double_t* a = p.h->GetArray();
  for(std::size_t i=0, n=p.bins.size(); i<n; ++i)
    a[i+1] = p.bins[i]->GetContent();
  p.h->SetTitle(p.poly->GetTitle());
  p.h->SetEntries(p.poly->GetEntries());
  p.h->SetMinimum(p.poly->GetMinimumStored());
  p.h->SetMaximum(p.poly->GetMaximumStored());
}

//_____________________________________________________________________________
void
PolyLightSniffer::Swap(TVirtualPad* pad,
                       std::vector<std::pair<TObjLink*, TObject*>>& saved)
{
  if(!pad || !pad->GetListOfPrimitives()) return;
  for(auto lnk = pad->GetListOfPrimitives()->FirstLink(); lnk;
      lnk = lnk->Next()){
    TObject* obj = lnk->GetObject();
    if(auto sub = dynamic_cast<TVirtualPad*>(obj)){
      Swap(sub, saved);
    }else if(auto p = FindProxy(obj)){
      if(p->poly != obj) continue;
      Sync(*p);
      saved.emplace_back(lnk, obj);
      lnk->SetObject(p->h); // the draw option stays on the link
    }
  }
}

//_____________________________________________________________________________
// as TRootSniffer::ProduceJson() for one object
Bool_t
PolyLightSniffer::Stream(TObject* obj, const std::string& options,
                         std::string& res)
{
  TUrl url;
  url.SetOptions(options.c_str());
  url.ParseOptions();
  Int_t compact = -1;
  if(url.HasOption("compact"))
    compact = url.GetIntValueFromOptions("compact");
  res = TBufferJSON::ConvertToJSON(obj, obj->IsA(),
                                   compact >= 0 ? compact : 0).Data();
  return !res.empty();
}

//_____________________________________________________________________________
Bool_t
PolyLightSniffer::ProduceJson(const std::string& path,
                              const std::string& options, std::string& res)
{
  if(m_proxy.empty())
    return TRootSnifferFull::ProduceJson(path, options, res);

  const Target& t = Classify(path);
  switch(t.kind){
  case kPoly: // the TH2Poly item: its proxy
    Sync(*t.p);
    return Stream(t.p->h, options, res);
  case kProxyItem: // ?polyfull=1: the TH2Poly itself, template for the browser
    if(options.find("polyfull") != std::string::npos)
      return Stream(t.p->poly, options, res);
    Sync(*t.p);
    return TRootSnifferFull::ProduceJson(path, options, res);
  case kPad: {
    std::lock_guard<std::mutex> lock(Mutex());
    std::vector<std::pair<TObjLink*, TObject*>> saved;
    Swap(static_cast<TVirtualPad*>(t.obj), saved);
    Bool_t ret = kFALSE;
    try {
      ret = TRootSnifferFull::ProduceJson(path, options, res);
    } catch(...) {
      for(auto& s : saved) s.first->SetObject(s.second);
      throw;
    }
    for(auto& s : saved) s.first->SetObject(s.second);
    return ret;
  }
  default:
    return TRootSnifferFull::ProduceJson(path, options, res);
  }
}

//_____________________________________________________________________________
void
PolyLightSniffer::Collect(TFolder* folder, const std::string& prefix,
                          std::vector<std::pair<std::string, TObject*>>& out)
{
  if(!folder || !folder->GetListOfFolders()) return;
  for(auto obj : *folder->GetListOfFolders()){
    const std::string path = prefix + "/" + obj->GetName();
    if(auto sub = dynamic_cast<TFolder*>(obj))
      Collect(sub, path, out);
    else
      out.emplace_back(path, obj);
  }
}

//_____________________________________________________________________________
void
PolyLightSniffer::Setup(THttpServer* server)
{
  if(!server || m_proxy.empty()) return;

  std::vector<std::pair<std::string, TObject*>> items;
  Collect(GetTopFolder(), "", items);

  Int_t n_poly = 0, n_pad = 0;
  for(const auto& it : items){
    TObject* obj = it.second;
    Bool_t light = kFALSE;
    if(auto p = FindProxy(obj)){
      light = kTRUE; // the TH2Poly item and the proxy item
      if(p->poly == obj) ++n_poly;
    }else if(auto pad = dynamic_cast<TVirtualPad*>(obj)){
      light = HasProxy(pad);
      if(light) ++n_pad;
    }
    if(light)
      server->SetItemField(it.first.c_str(), "_after_request", kAfterRequest);
  }

  // proxy name -> proxy item, for polylight.mjs
  std::ostringstream os;
  os << "{";
  for(std::size_t i=0; i<m_proxy.size(); ++i)
    os << (i ? "," : "") << "\"" << m_proxy[i].h->GetName() << "\":\""
       << m_proxy[i].item << "\"";
  os << "}";
  server->SetItemField("/", "_polylight", os.str().c_str());
  if(!m_script.empty())
    server->SetItemField("/", "_autoload", m_script.c_str());

  std::cout << "#D PolyLightSniffer::Setup() " << m_proxy.size()
            << " light TH2Poly, items: " << n_poly << " TH2Poly, "
            << n_pad << " canvases" << std::endl;
}
