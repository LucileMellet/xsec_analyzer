// ROOT includes
#include "TH1.h"

/// XSecAnalyzer includes
#include "XSecAnalyzer/Selections/EventCategoriesNueCC0piBNB.hh"

std::map< int, std::pair< std::string, int > > NueCC0piBNB_MAP = {
 
  { kNuECCOther, {"#nu_{e} CC Other", kRed - 6 } },
  { kNuECC0piNp, {"#nu_{e} 0 #pi Np", kGreen - 3 } },
  { kNuECC0pi0p, {"#nu_{e} 0#pi 0p", kGreen + 3  } },
  { kNuMuCCPi0, { "#nu_{#mu} CC #pi^{0}", kBlue + 3 } },
  { kNuMuCC0piNp, { "#nu_{#mu} CC 0#pi Np", kMagenta - 1 } },
  { kNuMuCC0pi0p, { "#nu_{#mu} CC 0#pi 0p", kMagenta - 8 } },
  { kNuMuCCOther, { "#nu_{#mu} CC Other", kBlue-3 } },
  { kNCPi0, { "NC", kAzure-8 } },
  { kNCOther, { "NC", kAzure-9 } },
  { kOOFV, {"Out FV", kOrange +1 } },
  { kEXT, { "Other", kGray + 2 } },
  { kUnknown, { "Unknown", kBlack } }
};