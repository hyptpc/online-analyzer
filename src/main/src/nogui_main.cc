// Author: Tomonori Takahashi

#include <algorithm>
#include <iostream>
#include <iterator>
#include <string>
#include <vector>

#include <TROOT.h>

#include "JsRootUpdater.hh"
#include "Main.hh"
#include "Sigwait.hh"
#include "user_analyzer.hh"

using namespace analyzer;

TROOT theROOT("noGui", "analysis without GUI controller");

int main(int argc, char* argv[])
{
  std::vector<std::string> argV(argv, argv+argc);

  Main& g_main = Main::getInstance();
  g_main.initialize(argV);
  Sigwait& g_sigwait = Sigwait::getInstance();
  g_sigwait.run();

  // serve THttpServer requests also while waiting for events (online):
  // gSystem->ProcessEvents() every 200 ms under TThread::Lock(), which
  // Main::run() holds during process_event()
  JsRootUpdater::getInstance().start();

  g_main.setBatchMode(true);
  g_main.run();
  closeTFile();
  g_sigwait.kill();
  return 0;
}
