/* Prism Code, Copyright (c) 2026 Avi Shor. Free to use, with or without credit.
 * C++17 reader API over the proven C11 reader core (same sources as the C port):
 * the r721 worker read path plus the page-side retry chain, bit-exact with the
 * live JavaScript reader at https://getcombcode.github.io/. */
#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "../prism.hpp" // prism::Image

namespace prism {

struct ReadResult {
    bool ok = false;
    std::vector<uint8_t> bytes; /* decoded payload */
    std::string text;           /* UTF-8 payload when header type is text */
    int type = 0;               /* 0 text, 1 binary */
    int size = 0, ecc = 0, mode = 0;
    double quality = 0, radius = 0, sigma = 0;
    int corrected = 0, erasures = 0;
    std::string variant;        /* "original" | "generator-whitened" | "palette mixing" */
    std::string error;          /* failure reason when !ok */
};

/* Worker-equivalent read: mix gate -> legacy hypothesis flow -> DistFit.
   Honors the flags below exactly like the live worker's onmessage. */
ReadResult readFast(const Image& img);

/* Full page flow: plain roiRead -> mix roiRead -> front-stats heuristic ->
   27-filter retry chain -> second pass, with fb-style read deadlines and the
   page's wall-clock budget gates. */
ReadResult readChain(const Image& img);

/* Worker message flags (reset by readChain on exit, like the page wrapper). */
void setFlagMix(bool on);    /* palette-mixing mode */
void setFlagCalmed(bool on); /* median-of-10 calibration */
void setFlagDD(bool on);     /* dual-detect */
void setFlagPQ(bool on);     /* PQ detect path */
void setFlagVeil(bool on);   /* glare veil */
/* Per-attempt read budget in ms, posted like the page's __fastBudget
   (0 = worker default 950/700ms). readChain drives this itself. */
void setFastBudgetMs(double ms);

} // namespace prism
