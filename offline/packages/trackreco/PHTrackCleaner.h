// Tell emacs that this is a C++ source
//  -*- C++ -*-.

/*!
 *  \file		  PHTrackCleaner
 *  \brief		Class for deciding which track based on a given TPC seed is the best one
 *  \author	 Tony Frawley <afrawley@fsu.edu>
 */

#ifndef PHTRACKCLEANER_H
#define PHTRACKCLEANER_H

#include <fun4all/SubsysReco.h>

#include <map>
#include <string>
#include <vector>

class PHCompositeNode;
class SvtxTrack;
class SvtxTrackMap;
class TrkrCluster;
class TrackSeed;
class TrackSeedContainer;

class PHTrackCleaner : public SubsysReco
{
 public:
  PHTrackCleaner(const std::string &name = "PHTrackCleaner");

  ~PHTrackCleaner() override;

  int InitRun(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;

  void set_pp_mode(const bool flag) { _pp_mode = flag; }
  void set_quality_cut(const float cut) { quality_cut = cut; }

  void set_si_seed_exclusive(const bool flag) { m_si_seed_exclusive = flag; }
  void set_cluster_exclusive(const bool flag) { m_cluster_exclusive = flag; }

 private:
  int GetNodes(PHCompositeNode *topNode);
  void findGhostTracks();
  TrackSeed *getSiliconSeed(SvtxTrack *track) const;
  TrackSeed *getTpcSeed(SvtxTrack *track) const;
  static TrackSeed *findSeed(TrackSeedContainer *container, unsigned short id);

  SvtxTrackMap *_track_map{nullptr};
  SvtxTrack *_track{nullptr};
  TrackSeedContainer *_tpc_seed_map{nullptr};
  TrackSeedContainer *_silicon_seed_map{nullptr};

  double min_ndf = 25;
  float quality_cut = 150.0;
  bool _pp_mode = false;
  bool m_si_seed_exclusive = false;
  bool m_cluster_exclusive = false;

  // run totals for the exclusivity locks, printed in End()
  unsigned long m_n_candidates = 0;  // fitted tracks passing the ndf and quality cuts
  unsigned long m_n_kept = 0;        // tracks kept
  unsigned long m_n_rej_si = 0;      // candidates rejected because their Si seed was already used
  unsigned long m_n_rej_clus = 0;    // candidates rejected because a Si cluster was already used
  unsigned long m_n_tpc_lost = 0;    // TPC seeds with candidates but no kept track
};

#endif  // PHTRACKCLEANER_H
