#pragma once

// XSecAnalyzer includes
#include "XSecAnalyzer/Binning/BinSchemeBase.hh"

class BinScheme_BNBnue0pi : public BinSchemeBase {

  public:

    BinScheme_BNBnue0pi();
    virtual void DefineBlocks() override;
};
