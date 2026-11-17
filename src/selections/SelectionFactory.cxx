
// XSecAnalyzer includes
#include "XSecAnalyzer/Selections/CC1mu1p0pi.hh"
#include "XSecAnalyzer/Selections/CC1mu2p0pi.hh"
#include "XSecAnalyzer/Selections/CC1muNp0pi.hh"
#include "XSecAnalyzer/Selections/NueCC0piBNB.hh"
#include "XSecAnalyzer/Selections/NueCC0pi0pBNB.hh"
#include "XSecAnalyzer/Selections/NumuCC0pi0pBNB.hh"
#include "XSecAnalyzer/Selections/NumuCC0piNpBNB.hh"

#include "XSecAnalyzer/Selections/NuMICC1e.hh"
#include "XSecAnalyzer/Selections/DummySelection.hh"
#include "XSecAnalyzer/Selections/SelectionFactory.hh"

SelectionFactory::SelectionFactory() {
}

SelectionBase* SelectionFactory::CreateSelection(
  const std::string& selection_name )
{
  SelectionBase* sel;
  if ( selection_name == "CC1mu1p0pi" ) {
    sel = new CC1mu1p0pi;
  }
  else if ( selection_name == "CC1mu2p0pi" ) {
    sel = new CC1mu2p0pi;
  }
  else if ( selection_name == "CC1muNp0pi" ) {
    sel = new CC1muNp0pi;
  }
  else if ( selection_name == "NuMICC1e" ) {
    sel = new NuMICC1e;
  }
  else if ( selection_name == "NueCC0piBNB" ) {
  sel = new NueCC0piBNB;}

  else if ( selection_name == "NueCC0pi0pBNB" ) {
  sel = new NueCC0pi0pBNB;
  }
  else if ( selection_name == "NumuCC0piNpBNB" ) {
  sel = new NumuCC0piNpBNB;}

  else if ( selection_name == "NumuCC0pi0pBNB" ) {
  sel = new NumuCC0pi0pBNB;
  }
  else if ( selection_name == "Dummy" ) {
    sel = new DummySelection;
  }
  else {
    std::cerr << "Selection name requested: " << selection_name
      << " is not implemented in " << __FILE__ << '\n';
    throw;
  }

  // Ensure that the owned map of category definitions is set up
  sel->define_category_map();

  return sel;
}
