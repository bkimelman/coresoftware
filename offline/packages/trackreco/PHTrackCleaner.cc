#include "PHTrackCleaner.h"

#include "PHTrackCleaner.h"

/// Tracking includes

#include <trackbase/TrkrCluster.h>  // for TrkrCluster
#include <trackbase/TrkrClusterContainer.h>
#include <trackbase/TrkrDefs.h>            // for cluskey, getLayer, TrkrId
#include <trackbase_historic/SvtxTrack.h>  // for SvtxTrack, SvtxTrack::C...
#include <trackbase_historic/SvtxTrackMap.h>
#include <trackbase_historic/TrackSeedContainer.h>

#include <fun4all/Fun4AllReturnCodes.h>

#include <phool/getClass.h>
#include <phool/phool.h>

#include <algorithm>  // for sort
#include <climits>    // for UINT_MAX
#include <cmath>     // for sqrt, fabs, atan2, cos
#include <iostream>  // for operator<<, basic_ostream
#include <map>       // for map
#include <set>       // for _Rb_tree_const_iterator
#include <utility>   // for pair, make_pair
#include <vector>    // for vector

namespace
{
  struct Candidate
  {
    unsigned int track_id{0};
    unsigned int tpc_id{UINT_MAX};
    unsigned int si_id{UINT_MAX};
    double quality{0};
    unsigned int ndf{0};
  };
}  // namespace

//____________________________________________________________________________..
PHTrackCleaner::PHTrackCleaner(const std::string &name)
  : SubsysReco(name)
{
}

//____________________________________________________________________________..
PHTrackCleaner::~PHTrackCleaner() = default;

//____________________________________________________________________________..
int PHTrackCleaner::InitRun(PHCompositeNode *topNode)
{
  int ret = GetNodes(topNode);
  if (ret != Fun4AllReturnCodes::EVENT_OK)
  {
    return ret;
  }

  return ret;
}

//____________________________________________________________________________..
int PHTrackCleaner::process_event(PHCompositeNode * /*topNode*/)
{
  if (Verbosity() > 0)
  {
    std::cout << PHWHERE << " track map size " << _track_map->size() << std::endl;
  }

  std::set<unsigned int> track_keep_list;
  std::set<unsigned int> track_delete_list;

  unsigned int good_track = 0;  // for diagnostic output only
  unsigned int ok_track = 0;    // tracks to keep

  std::vector<Candidate> cands;
  // loop over the fitted tracks
  for (auto &[id, trk] : *_track_map)
  {
    if (!trk || trk->get_ndf() == UINT_MAX || trk->get_ndf() <= min_ndf) continue;
    const double q = trk->get_chisq() / trk->get_ndf();
    if (q >= 2 * quality_cut) continue;

    unsigned int tpc_id = UINT_MAX;
    if (auto *t = trk->get_tpc_seed())
    {
      tpc_id = _tpc_seed_map->find(t);
    }
    else if (trk->get_tpc_seed_id() < _tpc_seed_map->size())
    {
      tpc_id = trk->get_tpc_seed_id();
    }
    // an id pointing at an empty slot means no seed (see the Si seed note below)
    if (tpc_id != UINT_MAX && !_tpc_seed_map->get(tpc_id))
    {
      tpc_id = UINT_MAX;
    }
    if (tpc_id == UINT_MAX)
    {
      continue;
    }

    unsigned int si_id = UINT_MAX;
    if (auto *s = trk->get_silicon_seed())
    {
      si_id = _silicon_seed_map->find(s);
    }
    else if (trk->get_silicon_seed_id() < _silicon_seed_map->size())
    {
      si_id = trk->get_silicon_seed_id();
    }
    // slim (v5) TPC-only tracks store find(nullptr) as their Si seed id, i.e. the index
    // of the first empty slot in the Si seed container; treat empty slots as no Si seed
    if (si_id != UINT_MAX && !_silicon_seed_map->get(si_id))
    {
      si_id = UINT_MAX;
    }

    cands.push_back({id, tpc_id, si_id, q, trk->get_ndf()});
  }

  if (Verbosity() > 0)
  {
    std::cout << " track candidate  size " << cands.size() << std::endl;
  }

  // sort candidates by smallest quality, then largest ndf, then lowest track index
  std::sort(cands.begin(), cands.end(), [](const Candidate &a, const Candidate &b)
            { return a.quality != b.quality ? a.quality < b.quality : (a.ndf != b.ndf ? a.ndf > b.ndf : a.track_id < b.track_id); });

  std::set<unsigned int> usedTpc;
  std::set<unsigned int> usedSi;
  std::set<TrkrDefs::cluskey> usedClus;  // optional cluster-level lock
  std::set<unsigned int> candTpc;        // TPC seeds with at least one candidate

  unsigned int n_rej_si = 0;    // candidates rejected by the Si seed lock
  unsigned int n_rej_clus = 0;  // candidates rejected by the cluster lock

  for (const auto &c : cands)
  {
    candTpc.insert(c.tpc_id);
    // move on if TPC seed has been used already
    if (usedTpc.contains(c.tpc_id))
    {
      continue;
    }
    // move on if Si seed exists, running with mutually exclusive matching, and Si seed was already used
    if (c.si_id != UINT_MAX && m_si_seed_exclusive && usedSi.contains(c.si_id))
    {
      n_rej_si++;
      continue;
    }
    const TrackSeed *si_seed = (c.si_id != UINT_MAX) ? _silicon_seed_map->get(c.si_id) : nullptr;
    if (si_seed && m_cluster_exclusive && std::ranges::any_of(si_seed->begin_cluster_keys(), si_seed->end_cluster_keys(), [&](TrkrDefs::cluskey k)
                                                              { return usedClus.contains(k); }))
    {
      n_rej_clus++;
      continue;
    }
    track_keep_list.insert(c.track_id);
    usedTpc.insert(c.tpc_id);
    // only add Si to used list if Si exists
    if (c.si_id != UINT_MAX)
    {
      usedSi.insert(c.si_id);
      if (m_cluster_exclusive && si_seed)
      {
        usedClus.insert(si_seed->begin_cluster_keys(), si_seed->end_cluster_keys());
      }
    }
    ok_track++;
    if (c.quality < quality_cut)
    {
      good_track++;
    }

    if (Verbosity() > 1)
    {
      std::cout << "        best track for tpc_id " << c.tpc_id << " has track_id " << c.track_id << " best_ndf " << c.ndf << " chisq/ndf " << c.quality << " si_id " << c.si_id << std::endl;
    }
  }

  // TPC seeds that had candidates but ended up with no kept track
  const unsigned int n_tpc_lost = candTpc.size() - usedTpc.size();

  m_n_candidates += cands.size();
  m_n_kept += ok_track;
  m_n_rej_si += n_rej_si;
  m_n_rej_clus += n_rej_clus;
  m_n_tpc_lost += n_tpc_lost;

  if (Verbosity() > 0)
  {
    std::cout << " candidates " << cands.size() << " kept " << ok_track
              << " rejected by Si seed lock " << n_rej_si << " rejected by cluster lock " << n_rej_clus
              << " TPC seeds lost " << n_tpc_lost << std::endl;
    std::cout << " Number of good tracks with qual < " << quality_cut << "  is " << good_track << " OK tracks " << ok_track << std::endl;
  }

  // make a list of tracks that did not make the keep list
  for (auto &track_it : *_track_map)
  {
    auto id = track_it.first;

    auto set_it = track_keep_list.find(id);
    if (set_it == track_keep_list.end())
    {
      if (Verbosity() > 1)
      {
        std::cout << "    add id " << id << " to track_delete_list " << std::endl;
      }
      track_delete_list.insert(id);
    }
  }

  if (Verbosity() > 0)
  {
    std::cout << " track_delete_list size " << track_delete_list.size() << std::endl;
  }

  // delete failed tracks
  for (unsigned int it : track_delete_list)
  {
    if (Verbosity() > 1)
    {
      std::cout << " erasing track ID " << it << std::endl;
    }
    _track_map->erase(it);
  }

  if (Verbosity() > 0)
  {
    std::cout << "Track map size after choosing best silicon match: " << _track_map->size() << std::endl;
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

int PHTrackCleaner::End(PHCompositeNode * /*topNode*/)
{
  std::cout << "PHTrackCleaner::End - Si seed exclusive " << m_si_seed_exclusive
            << " cluster exclusive " << m_cluster_exclusive
            << " | candidates " << m_n_candidates << " kept " << m_n_kept
            << " rejected by Si seed lock " << m_n_rej_si << " rejected by cluster lock " << m_n_rej_clus
            << " TPC seeds lost " << m_n_tpc_lost << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}

int PHTrackCleaner::GetNodes(PHCompositeNode *topNode)
{
  _tpc_seed_map = findNode::getClass<TrackSeedContainer>(topNode, "TpcTrackSeedContainer");
  if (!_tpc_seed_map)
  {
    std::cout << PHWHERE << " ERROR: Can't find TpcTrackSeedContainer: " << std::endl;
    return Fun4AllReturnCodes::ABORTEVENT;
  }

  _silicon_seed_map = findNode::getClass<TrackSeedContainer>(topNode, "SiliconTrackSeedContainer");
  if (!_silicon_seed_map)
  {
    std::cout << PHWHERE << " ERROR: Can't find SiliconTrackSeedContainer " << std::endl;
    return Fun4AllReturnCodes::ABORTEVENT;
  }

  _track_map = findNode::getClass<SvtxTrackMap>(topNode, "SvtxTrackMap");
  if (!_track_map)
  {
    std::cout << PHWHERE << " ERROR: Can't find SvtxTrackMap: " << std::endl;
    return Fun4AllReturnCodes::ABORTEVENT;
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

TrackSeed *PHTrackCleaner::findSeed(TrackSeedContainer *container, unsigned short id)
{
  // find() does no bounds checking, so guard against unset (USHRT_MAX) or stale ids
  if (!container || id >= container->size())
  {
    return nullptr;
  }
  return *container->find(id);
}

TrackSeed *PHTrackCleaner::getSiliconSeed(SvtxTrack *track) const
{
  // SvtxTrack_v4 and earlier carry the seed pointer, SvtxTrack_v5 only the seed id
  if (TrackSeed *seed = track->get_silicon_seed())
  {
    return seed;
  }
  return findSeed(_silicon_seed_map, track->get_silicon_seed_id());
}

TrackSeed *PHTrackCleaner::getTpcSeed(SvtxTrack *track) const
{
  if (TrackSeed *seed = track->get_tpc_seed())
  {
    return seed;
  }
  return findSeed(_tpc_seed_map, track->get_tpc_seed_id());
}
