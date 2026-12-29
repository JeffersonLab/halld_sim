// FDCSplitAssign.cc - half assignment of split FDC cathode strips in random-trigger events (see FDCSplitAssign.h)

#include "FDCSplitAssign.h"

#include <cmath>
#include <vector>
#include <algorithm>
#include <utility>

namespace {

// cuts, tuned on the random-trigger truth sample (2026-12-29)
const double TW = 45.;     // ns, wire - strip time window
const double TS = 30.;     // ns, strip - strip time window
const double STW = 10.;    // ns, wire time scale in the score
const double STS = 10.;    // ns, other-strip time scale in the score
const double RTOL = 1.5;   // cm, agreement of the predicted strip coordinate
const double SU = 0.25;    // cm, strip coordinate scale in the score
const double VMIN = 0.;    // cm, |v| below this is ambiguous
const double DCHI = 0.;    // score margin of a competing opposite-side point
const int SPLIT_FIRST = 85, SPLIT_LAST = 108;

double theta(int plane) { return (plane == 1) ? M_PI - 1.309 : 1.309; }
double xwire(int n) { return -47.5 + (n - 1) * 1.0; }
double ustrip(int n) { return (n - 1) * 0.5 - 47.75; }
bool bottom_from_v(int plane, double v) { return (plane == 1) ? v > 0 : v < 0; }

struct wire_hit { double x, t; };
struct strip_hit { int strip; double t, q; };

// returns 1 (bottom), 0 (top) or -1 (undecided); method: 0 triplet, 1 wire only, 2 strip only, 3 undecided
int decide(int p, int n, double t, const std::vector<wire_hit> &wires, const std::vector<strip_hit> &other, int &method)
{
   double tp = theta(p), to = theta(4 - p);
   double up = ustrip(n);
   std::vector<strip_hit> ocand;
   for (auto &o : other)
      if (std::fabs(o.t - t) < TS)
         ocand.push_back(o);
   std::vector<std::pair<double, double> > best;   // (score, v)
   for (auto &w : wires) {
      double dtw = w.t - t;
      if (std::fabs(dtw) >= TW)
         continue;
      for (auto &o : ocand) {
         double uo = ustrip(o.strip);
         double y = -(uo + w.x * std::cos(to)) / std::sin(to);
         double du = (-w.x * std::cos(tp) - y * std::sin(tp)) - up;
         if (std::fabs(du) >= RTOL)
            continue;
         double v = -w.x * std::sin(tp) + y * std::cos(tp);
         double score = (du / SU) * (du / SU) + (dtw / STW) * (dtw / STW) + ((o.t - t) / STS) * ((o.t - t) / STS);
         best.push_back(std::make_pair(score, v));
      }
   }
   if (best.size() > 0) {
      std::sort(best.begin(), best.end());
      double s0 = best[0].first, v0 = best[0].second;
      method = 0;
      if (std::fabs(v0) < VMIN) {
         method = 3;
         return -1;
      }
      bool b0 = bottom_from_v(p, v0);
      for (size_t i = 1; i < best.size(); ++i) {
         if (best[i].first > s0 + DCHI)
            break;
         if (std::fabs(best[i].second) >= VMIN && bottom_from_v(p, best[i].second) != b0) {
            method = 3;
            return -1;
         }
      }
      return b0;
   }
   // wire only: every wire hit in time gives a point on the split strip; decided if all of them lie on one side
   std::vector<double> vs;
   for (auto &w : wires) {
      if (std::fabs(w.t - t) >= TW)
         continue;
      double y = -(up + w.x * std::cos(tp)) / std::sin(tp);
      vs.push_back(-w.x * std::sin(tp) + y * std::cos(tp));
   }
   if (vs.size() > 0) {
      int nb = 0, nt = 0;
      bool all_clear = true;
      for (double v : vs) {
         if (std::fabs(v) < VMIN) {
            all_clear = false;
            continue;
         }
         if (bottom_from_v(p, v))
            ++nb;
         else
            ++nt;
      }
      if (all_clear && (nb == 0) != (nt == 0)) {
         method = 1;
         return nb > 0;
      }
      if (ocand.size() == 0) {
         method = 3;
         return -1;
      }
   }
   if (ocand.size() > 0) {
      // other-plane strip only: partner with the largest charge (first of equals)
      size_t ib = 0;
      for (size_t i = 1; i < ocand.size(); ++i)
         if (ocand[i].q > ocand[ib].q)
            ib = i;
      double uo = ustrip(ocand[ib].strip);
      double a11 = -std::cos(tp), a12 = -std::sin(tp), a21 = -std::cos(to), a22 = -std::sin(to);
      double det = a11 * a22 - a12 * a21;
      double x = (up * a22 - a12 * uo) / det;
      double y = (a11 * uo - a21 * up) / det;
      double v = -x * std::sin(tp) + y * std::cos(tp);
      if (std::fabs(v) < VMIN) {
         method = 3;
         return -1;
      }
      method = 2;
      return bottom_from_v(p, v);
   }
   method = 3;
   return -1;
}

struct hit_copy {
   float q, t;
   std::vector<float> peakAmp;
};

hit_copy copy_hit(hddm_s::FdcCathodeHit &h)
{
   hit_copy c;
   c.q = h.getQ();
   c.t = h.getT();
   hddm_s::FdcDigihitList digi = h.getFdcDigihits();
   for (auto d = digi.begin(); d != digi.end(); ++d)
      c.peakAmp.push_back(d->getPeakAmp());
   return c;
}

void fill_hits(hddm_s::FdcCathodeStrip &s, const std::vector<hit_copy> &hits)
{
   for (auto &c : hits) {
      hddm_s::FdcCathodeHitList h = s.addFdcCathodeHits();
      h().setQ(c.q);
      h().setT(c.t);
      for (float a : c.peakAmp) {
         hddm_s::FdcDigihitList d = h().addFdcDigihits();
         d().setPeakAmp(a);
      }
   }
}

} // namespace

bool fdc_split_numbering_present(hddm_s::HDDM &record)
{
   hddm_s::FdcCathodeStripList strips = record.getFdcCathodeStrips();
   for (auto s = strips.begin(); s != strips.end(); ++s)
      if (s->getStrip() > 1000)
         return true;
   return false;
}

void assign_fdc_split_halves(hddm_s::HDDM &record, std::function<double()> uniform, fdc_split_assign_counts &counts)
{
   hddm_s::FdcChamberList chambers = record.getFdcChambers();
   for (auto ch = chambers.begin(); ch != chambers.end(); ++ch) {
      std::vector<wire_hit> wires;
      hddm_s::FdcAnodeWireList wl = ch->getFdcAnodeWires();
      for (auto w = wl.begin(); w != wl.end(); ++w) {
         hddm_s::FdcAnodeHitList hl = w->getFdcAnodeHits();
         for (auto h = hl.begin(); h != hl.end(); ++h)
            wires.push_back(wire_hit{xwire(w->getWire()), h->getT()});
      }
      std::vector<strip_hit> plane_hits[4];
      hddm_s::FdcCathodeStripList sl = ch->getFdcCathodeStrips();
      for (auto s = sl.begin(); s != sl.end(); ++s) {
         int p = s->getPlane();
         if (p != 1 && p != 3)
            continue;
         int n = s->getStrip();
         if (n > 1000)
            n -= 1000;
         hddm_s::FdcCathodeHitList hl = s->getFdcCathodeHits();
         for (auto h = hl.begin(); h != hl.end(); ++h)
            plane_hits[p].push_back(strip_hit{n, h->getT(), h->getQ()});
      }
      // decide every hit of strips 85-108, then apply (renumber or divide the element) after the loop
      std::vector<std::pair<int, std::vector<bool> > > flags;   // (element index in sl, bottom flag per hit)
      int is = 0;
      for (auto s = sl.begin(); s != sl.end(); ++s, ++is) {
         int p = s->getPlane();
         int n = s->getStrip();
         if ((p != 1 && p != 3) || n < SPLIT_FIRST || n > SPLIT_LAST)
            continue;
         std::vector<bool> f;
         hddm_s::FdcCathodeHitList hl = s->getFdcCathodeHits();
         for (auto h = hl.begin(); h != hl.end(); ++h) {
            int method;
            int b = decide(p, n, h->getT(), wires, plane_hits[4 - p], method);
            if (b < 0)
               b = (uniform() < 0.5);
            if (method == 0) ++counts.triplet;
            else if (method == 1) ++counts.wire_only;
            else if (method == 2) ++counts.strip_only;
            else ++counts.drawn;
            f.push_back(b == 1);
         }
         if (f.size() > 0)
            flags.push_back(std::make_pair(is, f));
      }
      for (auto &e : flags) {
         // the element list is fetched again here because elements may have been appended to it by an earlier division
         hddm_s::FdcCathodeStrip &s = ch->getFdcCathodeStrips()(e.first);
         const std::vector<bool> &f = e.second;
         int nbot = std::count(f.begin(), f.end(), true);
         if (nbot == 0)
            continue;
         if (nbot == (int)f.size()) {
            s.setStrip(s.getStrip() + 1000);
            continue;
         }
         // divide the element: bottom-half hits move to a new element numbered strip + 1000
         ++counts.split_elements;
         std::vector<hit_copy> keep, move;
         hddm_s::FdcCathodeHitList hl = s.getFdcCathodeHits();
         int ih = 0;
         for (auto h = hl.begin(); h != hl.end(); ++h, ++ih)
            (f[ih] ? move : keep).push_back(copy_hit(*h));
         s.deleteFdcCathodeHits();
         fill_hits(s, keep);
         hddm_s::FdcCathodeStripList ns = ch->addFdcCathodeStrips(1, -1);
         ns().setPlane(s.getPlane());
         ns().setStrip(s.getStrip() + 1000);
         fill_hits(ns(), move);
      }
   }
}
