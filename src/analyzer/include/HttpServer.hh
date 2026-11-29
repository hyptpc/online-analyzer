// -*- C++ -*-

#ifndef HTTP_SERVER_HH
#define HTTP_SERVER_HH

class TCanvas;
class TH1D;
class TH2Poly;
class PolyLightSniffer;
class THttpServer;
class TMacro;
class TObject;

//______________________________________________________________________________
class HttpServer
{
public:
  static HttpServer& GetInstance();
  ~HttpServer();

private:
  HttpServer();
  HttpServer(const HttpServer&);
  HttpServer& operator =(const HttpServer&);

private:
  THttpServer           *m_server;
  PolyLightSniffer      *m_sniffer;
  Int_t                  m_port;
  std::vector<TH1*>      m_th1_list;

public:
  // serve the files of the local directory path at the URL prefix (e.g. "tpcmap/")
  void AddLocation(TString prefix, TString path);
  void CreateItem(TString name, TString desc);
  void Hide(TString dir);
  void Open();
  void MakePs(Int_t run_number);
  void Begin();
  void Register(TObject *obj, TString subdir="/");
  void Register(TList *list, TList *parent=nullptr);
  void Register(TMacro *macro);
  void Register(TString dir, TString command);
  void ResetAll();
  void SetPort(Int_t port){ m_port = port; }
  void SetItemField(TString dir, TString key, TString val);
  // serve poly to JSROOT as its proxy (bin contents only, see
  // PolyLightSniffer.hh); proxy_item is the item path of the proxy
  void AddPolyProxy(TH2Poly* poly, TH1D* proxy, TString proxy_item);
  // URL of web/polylight.mjs, which rebuilds the TH2Poly in the browser
  void SetPolyLightScript(TString url);

};

//______________________________________________________________________________
inline HttpServer&
HttpServer::GetInstance()
{
  static HttpServer g_instance;
  return g_instance;
}

#endif
