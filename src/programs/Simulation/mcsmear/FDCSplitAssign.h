// FDCSplitAssign.h - half assignment of split FDC cathode strips in random-trigger events
//
// Cathode strips 85-108 of every FDC plane are split at the beam line into two halves read by separate fADC125 channels. Since the
// fdc_split_strips_rtj fix, the bottom half (data strip_type 3) is stored in hddm_s as strip + 1000 by halld_recon's DEventWriterHDDM,
// HDGeant4 and HDGeant. Random-trigger files written before the fix carry both halves under the same strip number, so the merge would let
// a random pulse on one half shadow a simulated pulse on the other. assign_fdc_split_halves() puts each hit of strips 85-108 of such an
// event on its half, from the crossing of the hit strip with the wires and the strips of the other cathode plane of the same chamber:
//   1. triplet: a wire hit within TW of the strip time and an other-plane strip hit within TS give a point (x from the wire, y from the
//      other strip); it is accepted if its predicted coordinate across the hit strip agrees with the strip within RTOL. The accepted point
//      with the smallest (du/SU)^2 + (dt_wire/STW)^2 + (dt_strip/STS)^2 decides the half by the sign of its position along the strip.
//   2. no triplet: wire only (every wire hit within TW puts the hit on the same side), then other-plane strip only (partner with the
//      largest charge within TS).
//   3. otherwise the half is drawn with probability 1/2.
// Validated against a truth sample (1921 random-trigger events of run 120313 written with the split numbering, 91,400 split-strip hits):
// 96.1% of the hits on the right half, 3.9% on the wrong one (2026-12-29).
//
// Geometry (chamber frame of HDGeant4 GlueXSensitiveDetectorFDC): wire n at x = -47.5 + (n-1) cm, wires along y; cathode plane p has
// theta = pi - 75 deg (p = 1) or 75 deg (p = 3); strip coordinate u = -x cos(theta) - y sin(theta), strip n at u = (n-1)*0.5 - 47.75 cm;
// position along the strip v = -x sin(theta) + y cos(theta); bottom half (+1000) at v > 0 in plane 1 and v < 0 in plane 3.

#ifndef _FDCSPLITASSIGN_H_
#define _FDCSPLITASSIGN_H_

#include <HDDM/hddm_s.hpp>
#include <functional>

struct fdc_split_assign_counts {
   long triplet = 0;        // decided by a wire + other-plane strip crossing
   long wire_only = 0;      // decided by the wire hits alone
   long strip_only = 0;     // decided by the other-plane strip alone
   long drawn = 0;          // undecided, half drawn with probability 1/2
   long split_elements = 0; // strip elements whose hits were divided between the two halves
};

// Returns true if the event already carries split-strip numbering (a cathode strip above 1000); the event is then left unchanged.
bool fdc_split_numbering_present(hddm_s::HDDM &record);

// Assigns every hit of cathode strips 85-108 to its half and renumbers bottom-half hits strip + 1000; uniform() returns a random
// number in [0,1) for undecided hits. Adds to counts.
void assign_fdc_split_halves(hddm_s::HDDM &record, std::function<double()> uniform, fdc_split_assign_counts &counts);

#endif // _FDCSPLITASSIGN_H_
