#include <algorithm>
#include <cmath>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

#include "ribbit-utils.hpp"

using NavigationUtils::LLA;
using NavigationUtils::Wind;

struct RouteRequest {
  LLA base;
  std::vector<LLA> deliveries;
  Wind steady_wind;
  double aircraft_speed_kmh;
  double fuel_capacity_km;  // Max flight distance on one tank
  
  void validate() const {
    if (deliveries.empty()) {
      throw std::invalid_argument("No deliveries specified");
    }
    if (deliveries.size() > 1000) {
      throw std::invalid_argument("Too many deliveries (max 1000 supported)");
    }
    
    if (aircraft_speed_kmh <= 0) {
      throw std::invalid_argument("Aircraft speed must be positive");
    }
    if (aircraft_speed_kmh < 50.0 || aircraft_speed_kmh > 1000.0) {
      throw std::invalid_argument(
        "Aircraft speed out of reasonable range: " + std::to_string(aircraft_speed_kmh) + 
        " km/h (expected: 50-1000 km/h)");
    }
    if (fuel_capacity_km <= 0) {
      throw std::invalid_argument("Fuel capacity must be positive");
    }
    
    if (steady_wind.speed_kmh < 0) {
      throw std::invalid_argument("Wind speed cannot be negative");
    }
    if (steady_wind.direction_deg < 0.0 || steady_wind.direction_deg >= 360.0) {
      throw std::invalid_argument(
        "Wind direction out of valid range: " + std::to_string(steady_wind.direction_deg) + 
        " degrees (expected: [0, 360))");
    }
    
    auto validate_coordinates = [](const LLA& location, const std::string& label) {
      if (location.lat < -90.0 || location.lat > 90.0) {
        throw std::invalid_argument(
          label + " latitude out of valid range: " + std::to_string(location.lat) + 
          " degrees (expected: [-90, 90])");
      }
      if (location.lon < -180.0 || location.lon > 180.0) {
        throw std::invalid_argument(
          label + " longitude out of valid range: " + std::to_string(location.lon) + 
          " degrees (expected: [-180, 180])");
      }
    };
    
    validate_coordinates(base, "Base");
    for (size_t i = 0; i < deliveries.size(); ++i) {
      validate_coordinates(deliveries[i], "Delivery[" + std::to_string(i) + "]");
    }
  }
};

// Base class for TSP algorithms 
class TSPSolver {
 public:
  virtual ~TSPSolver() = default;

  virtual std::vector<int> solve(
      int num_deliveries,
      const std::vector<std::vector<double>>& edge_costs) const = 0;
};

// Held-Karp DP - O(n² × 2^n) 
class HeldKarpDPSolver : public TSPSolver {
public:
  std::vector<int> solve(
      int num_deliveries,
      const std::vector<std::vector<double>>& edge_costs) const override {
    
    if (num_deliveries == 0) return {};
    
    // base_index: index of the depot / start (assumed to be last index in edge_costs).
    const int base_index = num_deliveries;

    // FULL_MASK is 2^n. Each bit represents whether a delivery (0..n-1) has been visited.
    // e.g. if num_deliveries==3: FULL_MASK == 8 (binary 1000), valid masks are 0..7.
    const int FULL_MASK = (1 << num_deliveries); 

    // Infinity for unreachable states.
    constexpr double INF = std::numeric_limits<double>::infinity();
    
    // -----------------------------------------------------------
    // DP table:
    // minimum_cost[mask][j] = minimum cost to start at base, visit exactly the set `mask`
    // (mask uses bits 0..n-1) and finish at delivery `j` (where j is included in mask).
    // mask ranges [0, FULL_MASK-1], j ranges [0, num_deliveries-1].
    // -----------------------------------------------------------
    std::vector<std::vector<double>> minimum_cost(
        FULL_MASK, std::vector<double>(num_deliveries, INF));

    // parent_delivery[mask][j] records the previous delivery index `i` that led to the
    // best known minimum_cost[mask][j]. This enables reconstructing the path.
    std::vector<std::vector<int>> parent_delivery(
        FULL_MASK, std::vector<int>(num_deliveries, -1));

    // ---------------------
    // Base case: single-delivery masks.
    // If mask == (1 << k) and we end at k, the cost is simply cost(base -> k).
    // This seeds the dynamic program.
    // ---------------------
    for (int delivery = 0; delivery < num_deliveries; ++delivery) {
      int single_delivery_mask = (1 << delivery);
      minimum_cost[single_delivery_mask][delivery] = edge_costs[base_index][delivery];
      // parent stays -1 because we came directly from base (no previous delivery).
    }

    // ---------------------
    // Main DP loop.
    // We iterate over all masks (subsets of deliveries) and for each valid ending `ending_delivery`
    // attempt to extend the tour by visiting a yet-unvisited delivery `next_delivery`.
    // Note: masks are iterated increasing from 1..FULL_MASK-1. This works because every extension
    // always creates a larger mask (we only rely on already computed smaller masks).
    // ---------------------
    for (int visited_mask = 1; visited_mask < FULL_MASK; ++visited_mask) {

      // ending_delivery - The index of the delivery where the current partial route (DP state) ends
      for (int ending_delivery = 0; ending_delivery < num_deliveries; ++ending_delivery) {

        // If ending_delivery is not in visited_mask, skip — this state is invalid.
        if (!(visited_mask & (1 << ending_delivery))) continue;
        
        double current_cost = minimum_cost[visited_mask][ending_delivery];
        // If this state is unreachable, skip.
        if (current_cost >= INF) continue;
        
        // unvisited_mask: bits for deliveries we haven't visited (within 0..n-1).
        // (FULL_MASK - 1) is the mask with all delivery bits set.
        int unvisited_mask = (~visited_mask) & (FULL_MASK - 1);

        // Iterate over individual set bits of unvisited_mask:
        // `remaining_bits` loops through each 1-bit; the trick (x & -x) isolates lowest set bit.
        for (int remaining_bits = unvisited_mask; remaining_bits; 
             remaining_bits &= (remaining_bits - 1)) {
          int single_bit = remaining_bits & -remaining_bits; // lowest set bit
          int next_delivery = __builtin_ctz(single_bit);  // index of that bit
          
          // Cost to extend the route: cost so far + cost(ending_delivery -> next_delivery)
          double new_cost = current_cost + edge_costs[ending_delivery][next_delivery];
          int new_mask = visited_mask | (1 << next_delivery); //turns on the bit for next_delivery
          
          // Relaxation: if we found a better way to reach new_mask finishing at next_delivery,
          // update cost and record parent (we came from ending_delivery).
          if (new_cost < minimum_cost[new_mask][next_delivery]) {
            minimum_cost[new_mask][next_delivery] = new_cost;
            parent_delivery[new_mask][next_delivery] = ending_delivery;
          }
        }
      }
    }

    // ---------------------
    // Finalization: all_visited_mask has all delivery bits set.
    // At this point, minimum_cost[all_visited_mask][j] is the best cost to start at base,
    // visit all deliveries, and finish at delivery j (but NOT including the cost to return to base).
    // In the canonical TSP (start & end at base), we must add cost(j -> base) and pick the best j.
    // ---------------------
    int all_visited_mask = FULL_MASK - 1;
    
    // Find the best ending delivery by considering the return-to-base cost
    double best_total_cost = INF;
    int best_ending_delivery = -1;
    
    for (int j = 0; j < num_deliveries; ++j) {
      double cost_with_return = minimum_cost[all_visited_mask][j] + edge_costs[j][base_index];
      if (cost_with_return < best_total_cost) {
        best_total_cost = cost_with_return;
        best_ending_delivery = j;
      }
    }
    
    if (best_total_cost >= INF) {
      throw std::runtime_error("No valid delivery order found (Held-Karp)");
    }

    // ---------------------
    // Reconstruct delivery order from parent_delivery.
    // We know the tour ends at best_ending_delivery and mask == all_visited_mask. Walk parents
    // backwards to recover the sequence of deliveries in reverse, then invert.
    // ---------------------
    std::vector<int> delivery_order(num_deliveries);
    int current_delivery = best_ending_delivery;
    int current_mask = all_visited_mask;
    
    for (int position = num_deliveries - 1; position >= 0; --position) {
      delivery_order[position] = current_delivery;
      int previous_delivery = parent_delivery[current_mask][current_delivery];
      // Remove current_delivery bit from the mask: we move to the smaller subproblem.
      current_mask ^= (1 << current_delivery);
      current_delivery = previous_delivery;
      // If previous_delivery == -1 here, it means we reached a delivery that was directly reached
      // from the base in the base case (that's valid). After setting current_delivery to -1,
      // the next loop iteration must not try to index parent_delivery with -1; however, in a
      // correct DP trace the loop will finish after consuming all positions. Still be mindful.
    }

    // delivery_order is the sequence of deliveries (indices 0..n-1) in visit order.
    return delivery_order;
  }
};

class HeuristicSolver : public TSPSolver {
public:
  std::vector<int> solve(
      int num_deliveries,
      const std::vector<std::vector<double>>& edge_costs) const override {
    
    if (num_deliveries == 0) return {};
    
    // Step 1: Build initial solution using Nearest Neighbor greedy heuristic
    std::vector<int> delivery_order = findOrderNearestNeighbor(
        num_deliveries, edge_costs);
    
    // Step 2: Improve solution with 2-opt local search
    improveOrderWithTwoOpt(delivery_order, num_deliveries, edge_costs, 5);
    
    return delivery_order;
  }

private:

  std::vector<int> findOrderNearestNeighbor(
      int num_deliveries,
      const std::vector<std::vector<double>>& edge_costs) const {
    
    const int base_index = num_deliveries;
    
    std::unordered_set<int> unvisited_deliveries;
    for (int i = 0; i < num_deliveries; ++i) {
      unvisited_deliveries.insert(i);
    }
    
    std::vector<int> delivery_order;
    delivery_order.reserve(num_deliveries);
    
    // Start with delivery closest to Base (use std::min_element)
    auto min_it = std::min_element(
        edge_costs[base_index].begin(),
        edge_costs[base_index].begin() + num_deliveries);
    int starting_delivery = std::distance(edge_costs[base_index].begin(), min_it);
    
    int current_delivery = starting_delivery;
    delivery_order.push_back(current_delivery);
    unvisited_deliveries.erase(current_delivery);  // O(1) operation!
    
    // Greedily add nearest neighbor
    while (!unvisited_deliveries.empty()) {
      // Find nearest unvisited delivery using std::min_element
      auto nearest_it = std::min_element(
          unvisited_deliveries.begin(),
          unvisited_deliveries.end(),
          [&](int a, int b) {
            return edge_costs[current_delivery][a] < edge_costs[current_delivery][b];
          });
      
      int nearest_delivery = *nearest_it;
      delivery_order.push_back(nearest_delivery);
      unvisited_deliveries.erase(nearest_delivery);  // O(1) operation!
      current_delivery = nearest_delivery;
    }
    
    return delivery_order;
  }

  void improveOrderWithTwoOpt(
      std::vector<int>& delivery_order,
      int num_deliveries,
      const std::vector<std::vector<double>>& edge_costs,
      int maximum_passes) const {
    
    if (num_deliveries < 4) return;
    
    for (int pass = 0; pass < maximum_passes; ++pass) {
      bool found_improvement = false;
      
      for (int i = 0; i < num_deliveries - 3; ++i) {
        for (int k = i + 2; k < num_deliveries - 1; ++k) {
          int delivery_a = delivery_order[i];
          int delivery_b = delivery_order[i+1];
          int delivery_c = delivery_order[k];
          int delivery_d = delivery_order[k+1];
          
          double cost_before = edge_costs[delivery_a][delivery_b] + 
                               edge_costs[delivery_c][delivery_d];
          double cost_after = edge_costs[delivery_a][delivery_c] + 
                              edge_costs[delivery_b][delivery_d];
          
          if (cost_after + 1e-12 < cost_before) {
            std::reverse(delivery_order.begin() + i + 1, 
                        delivery_order.begin() + k + 1);
            found_improvement = true;
          }
        }
      }
      
      if (!found_improvement) break;
    }
  }
};


class FuelOptimizer {
public:
  FuelOptimizer(
      int num_deliveries,
      double fuel_capacity_km,
      const std::vector<std::vector<double>>& distance_km,
      const std::vector<std::vector<double>>& edge_cost)
    : num_deliveries_(num_deliveries),
      fuel_capacity_km_(fuel_capacity_km),
      distance_km_(distance_km),
      edge_cost_(edge_cost) {}

  std::pair<double, std::vector<int>> optimizeFuelStops(
      const std::vector<int>& delivery_order) const {
    
    constexpr double INF = std::numeric_limits<double>::infinity();
    
    // Pre-compute all segment costs: segment_cost_table[i][j] = cost of Base -> deliveries[i..j] -> Base
    std::vector<std::vector<double>> segment_cost_table(num_deliveries_, 
                                                         std::vector<double>(num_deliveries_, INF));
    
    for (int i = 0; i < num_deliveries_; ++i) {
      for (int j = i; j < num_deliveries_; ++j) {
        segment_cost_table[i][j] = calculateSegmentCost(delivery_order, i, j);
      }
    }
    // A -> B -> C -> D
    // B -> C -> D
    // C -> D
    // D

    //minimum_cost[k] is the best total cost to complete the first k deliveries in delivery_order (indices [0..k-1])
    std::vector<double> minimum_cost(num_deliveries_ + 1, INF);
    minimum_cost[0] = 0.0; //base case: no deliveries, cost is 0

    std::vector<int> previous_split_point(num_deliveries_ + 1, -1);
    
    for (int k = 1; k <= num_deliveries_; ++k) { 
      //k is the index of the delivery where the current partial route (DP state) ends
      //grabs a segment of the route, from i to k-1
      double best_cost = INF;
      int best_refuel_point = -1;
      

      // If delivery_order = [A,B,C] and k=3, the loop considers last segments [A..C], [B..C], and [C]. [A..C] might be infeasible or just more expensive than splitting at B
      for (int i = 0; i < k; ++i) {
        // Try making the last trip cover deliveries [i..k-1]
        // Look up pre-computed segment cost: Base -> deliveries[i..k-1] -> Base
        double segment_cost = segment_cost_table[i][k - 1];
        // segment_cost is Base -> deliveries[i..k-1] -> Base;
        // if INF, that trip isn't possible with current fuel.
        if (segment_cost >= INF) continue;
        
        // Total = best plan for the first i deliveries + this last trip
        double total_cost = minimum_cost[i] + segment_cost;
        if (total_cost < best_cost) { //at i = 0, best_cost is INF, so total_cost will be set to segment_cost, then best_cost will be set to total_cost and best_refuel_point will be set to i
          best_cost = total_cost;
          best_refuel_point = i;
        }
      }
      
      // Save: best total for the first k deliveries, and where that last trip started
      minimum_cost[k] = best_cost;
      previous_split_point[k] = best_refuel_point;
    }
    
    if (minimum_cost[num_deliveries_] >= INF) {
      throw std::runtime_error("No feasible route under fuel capacity.");
    }
    
    return {minimum_cost[num_deliveries_], previous_split_point};
  }

  std::vector<LLA> buildRoute(
      const std::vector<int>& delivery_order,
      const std::vector<int>& previous_split_point,
      const std::vector<LLA>& nodes) const {
    
    const int base_index = num_deliveries_;
    
    std::vector<std::pair<int,int>> fuel_segments;
    for (int k = num_deliveries_; k > 0; ) {
      int previous_refuel = previous_split_point[k];
      if (previous_refuel < 0) {
        throw std::runtime_error("Route reconstruction failed - invalid split points.");
      }
      fuel_segments.push_back({previous_refuel, k - 1});
      k = previous_refuel;
    }
    std::reverse(fuel_segments.begin(), fuel_segments.end());

    std::vector<LLA> complete_route;
    complete_route.push_back(nodes[base_index]);
    
    for (const auto& segment : fuel_segments) {
      for (int delivery_idx = segment.first; delivery_idx <= segment.second; ++delivery_idx) {
        complete_route.push_back(nodes[delivery_order[delivery_idx]]);
      }
      complete_route.push_back(nodes[base_index]);
    }
    
    return complete_route;
  }

private:
  // Calculate segment cost: Base -> deliveries[start:end] -> Base
  double calculateSegmentCost(
      const std::vector<int>& delivery_order,
      int start_index,
      int end_index) const {
    
    constexpr double INF = std::numeric_limits<double>::infinity();

    //indexing scheme: 
    //deliveries occupy indices 0..(n-1), and the base is placed at index n.
    const int base_index = num_deliveries_;
    
    // If the distance from the base to the start index is greater than the fuel capacity, return infinity, this is because each segment fits between two bases, starts at a base and ends at a base.
    if (distance_km_[base_index][delivery_order[start_index]] > fuel_capacity_km_) {
      return INF;
    }

    double cumulative_distance = distance_km_[base_index][delivery_order[start_index]];
    double total_cost = edge_cost_[base_index][delivery_order[start_index]];

    for (int k = start_index; k < end_index; ++k) {
      if (distance_km_[delivery_order[k]][delivery_order[k+1]] > fuel_capacity_km_) {
        return INF;
      }
      cumulative_distance += distance_km_[delivery_order[k]][delivery_order[k+1]];
      if (cumulative_distance > fuel_capacity_km_) {
        return INF;
      }
      total_cost += edge_cost_[delivery_order[k]][delivery_order[k+1]];
    }
    
    // needs to be able to fly back to the base
    if (distance_km_[delivery_order[end_index]][base_index] > fuel_capacity_km_) {
      return INF;
    }

    cumulative_distance += distance_km_[delivery_order[end_index]][base_index];
    if (cumulative_distance > fuel_capacity_km_) {
      return INF;
    }
    // this could be the cost of time or distance
    total_cost += edge_cost_[delivery_order[end_index]][base_index];
    
    return total_cost;
  }

  const int num_deliveries_;
  const double fuel_capacity_km_;
  const std::vector<std::vector<double>>& distance_km_;
  const std::vector<std::vector<double>>& edge_cost_;
};


class PlannerConfig {
public:
  PlannerConfig() = default;
  
  explicit PlannerConfig(int max_held_karp) : max_held_karp_dp_(max_held_karp) {}
  
  std::unique_ptr<TSPSolver> createSolver(int num_deliveries) const {
    if (num_deliveries <= max_held_karp_dp_) {
      return std::make_unique<HeldKarpDPSolver>();
    } else {
      return std::make_unique<HeuristicSolver>();
    }
  }
  
  int getMaxHeldKarpDP() const { return max_held_karp_dp_; }

private:
  int max_held_karp_dp_ = 22;
};

class RoutePlanner {
 public:
  static std::vector<LLA> calculateShortestRoute(const RouteRequest& request) {
    return calculateShortestRoute(request, PlannerConfig());
  }

  static std::vector<LLA> calculateFastestRoute(const RouteRequest& request) {
    return calculateFastestRoute(request, PlannerConfig());
  }
  
  static std::vector<LLA> calculateShortestRoute(const RouteRequest& request, const PlannerConfig& config) {
    return solve(request, Mode::DISTANCE, config);
  }

  static std::vector<LLA> calculateFastestRoute(const RouteRequest& request, const PlannerConfig& config) {
    return solve(request, Mode::TIME_WITH_WIND, config);
  }

 private:
  enum class Mode { DISTANCE, TIME_WITH_WIND };

  struct Engine {
    const RouteRequest &request;
    const PlannerConfig &config;
    Mode mode;
    int number_of_deliveries;
    double fuel_capacity_km;
    
    // Node indexing scheme: [0..n-1] = deliveries, [n] = base
    std::vector<LLA> nodes;
    std::vector<std::vector<double>> distance_km;  
    std::vector<std::vector<double>> edge_cost;    

    Engine(const RouteRequest &route_request, Mode optimization_mode, const PlannerConfig &planner_config) 
        : request(route_request), config(planner_config), mode(optimization_mode) {
      
      number_of_deliveries = static_cast<int>(request.deliveries.size());
      fuel_capacity_km = request.fuel_capacity_km;
      
      nodes.reserve(number_of_deliveries + 1);
      for (const auto &delivery : request.deliveries) {
        nodes.push_back(delivery);
      }
      nodes.push_back(request.base); // Base at index number_of_deliveries

      // Pre-compute all pairwise distances and costs
      const int total_nodes = number_of_deliveries + 1;
      distance_km.assign(total_nodes, std::vector<double>(total_nodes, 0.0));
      edge_cost.assign(total_nodes, std::vector<double>(total_nodes, 0.0));

      for (int i = 0; i < total_nodes; ++i) {
        for (int j = 0; j < total_nodes; ++j) {
          if (i == j) continue;
          
          double distance = NavigationUtils::haversine_km(nodes[i], nodes[j]);
          distance_km[i][j] = distance;
          
          if (mode == Mode::DISTANCE) {
            edge_cost[i][j] = distance;
          } else {
            double ground_speed = NavigationUtils::ground_speed_kmh(
              nodes[i], nodes[j], request.aircraft_speed_kmh, request.steady_wind);
            edge_cost[i][j] = distance / ground_speed;
          }
        }
      }
    }

    std::vector<LLA> run() {
      // Debug: Print request information
      std::cout << "[DEBUG] ========== Route Request ==========\n";
      std::cout << "[DEBUG] Base: (" << request.base.lat << ", " << request.base.lon 
                << ", alt=" << request.base.alt << ")\n";
      std::cout << "[DEBUG] Number of deliveries: " << number_of_deliveries << "\n";
      for (int i = 0; i < number_of_deliveries; ++i) {
        double dist_from_base = NavigationUtils::haversine_km(request.base, request.deliveries[i]);
        std::cout << "[DEBUG]   Delivery " << i << ": (" << request.deliveries[i].lat 
                  << ", " << request.deliveries[i].lon << ", alt=" << request.deliveries[i].alt 
                  << ") - Distance from base: " << std::fixed << std::setprecision(2) 
                  << dist_from_base << " km\n";
      }
      std::cout << "[DEBUG] Wind: speed=" << request.steady_wind.speed_kmh 
                << " km/h, direction=" << request.steady_wind.direction_deg << "°\n";
      std::cout << "[DEBUG] Aircraft speed: " << request.aircraft_speed_kmh << " km/h\n";
      std::cout << "[DEBUG] Fuel capacity: " << request.fuel_capacity_km << " km\n";
      std::cout << "[DEBUG] Mode: " << (mode == Mode::DISTANCE ? "DISTANCE" : "TIME_WITH_WIND") << "\n";
      std::cout << "[DEBUG] ====================================\n\n";
      
      if (number_of_deliveries == 0) {
        return {request.base, request.base};
      }

      std::unique_ptr<TSPSolver> solver = config.createSolver(number_of_deliveries);
      std::vector<int> delivery_order = solver->solve(number_of_deliveries, edge_cost);
      
      // Debug: Print delivery order
      std::cout << "[DEBUG] Delivery order: ";
      for (size_t i = 0; i < delivery_order.size(); ++i) {
        std::cout << delivery_order[i];
        if (i < delivery_order.size() - 1) std::cout << " -> ";
      }
      std::cout << std::endl;
      
      FuelOptimizer fuel_optimizer(number_of_deliveries, fuel_capacity_km, 
                                    distance_km, edge_cost);
      
      auto [total_cost, refuel_split_points] = fuel_optimizer.optimizeFuelStops(delivery_order);

      // Debug: Print total cost and refuel split points
      std::cout << "[DEBUG] Total cost: " << total_cost << std::endl;
      std::cout << "[DEBUG] Refuel split points: ";
      for (size_t i = 0; i < refuel_split_points.size(); ++i) {
        std::cout << refuel_split_points[i];
        if (i < refuel_split_points.size() - 1) std::cout << ", ";
      }
      std::cout << std::endl;
      
      return fuel_optimizer.buildRoute(delivery_order, refuel_split_points, nodes);
    }
  };

  static std::vector<LLA> solve(const RouteRequest& request, Mode optimization_mode, const PlannerConfig& config) {
    request.validate();
    Engine engine(request, optimization_mode, config);
    return engine.run();
  }
};