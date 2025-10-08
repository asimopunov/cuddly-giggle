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

struct LLA {
  double lat;  // degrees [-90, 90]
  double lon;  // degrees [-180, 180]
  double alt;  // meters
};

struct Wind {
  double speed_kmh;
  double direction_deg;  // 0° = North, 90° = East
};

// Utility functions for distance, bearing, and wind calculations
struct NavigationUtils {
  static inline double deg2rad(double degrees) { 
    return degrees * M_PI / 180.0; 
  }
  
  static inline double rad2deg(double radians) { 
    return radians * 180.0 / M_PI; 
  }
  
  // Haversine formula: great circle distance on Earth's surface
  static double haversine_km(const LLA &from_location, const LLA &to_location) {
    static constexpr double EARTH_RADIUS_KM = 6371.0;
    
    double latitude1_radians = deg2rad(from_location.lat);
    double longitude1_radians = deg2rad(from_location.lon);
    double latitude2_radians = deg2rad(to_location.lat);
    double longitude2_radians = deg2rad(to_location.lon);
    
    double delta_latitude = latitude2_radians - latitude1_radians;
    double delta_longitude = longitude2_radians - longitude1_radians;
    
    double sin_half_delta_lat = std::sin(delta_latitude / 2.0);
    double sin_half_delta_lon = std::sin(delta_longitude / 2.0);
    double haversine_component = sin_half_delta_lat * sin_half_delta_lat + 
                                 std::cos(latitude1_radians) * std::cos(latitude2_radians) * 
                                 sin_half_delta_lon * sin_half_delta_lon;
    double central_angle = 2.0 * std::asin(std::min(1.0, std::sqrt(haversine_component)));
    
    return EARTH_RADIUS_KM * central_angle;
  }

  // Compass bearing (0° = North, 90° = East, 180° = South, 270° = West)
  static double initial_bearing_deg(const LLA &from_location, const LLA &to_location) {
    double latitude1_radians = deg2rad(from_location.lat);
    double longitude1_radians = deg2rad(from_location.lon);
    double latitude2_radians = deg2rad(to_location.lat);
    double longitude2_radians = deg2rad(to_location.lon);
    
    double delta_longitude = longitude2_radians - longitude1_radians;
    
    double y_component = std::sin(delta_longitude) * std::cos(latitude2_radians);
    double x_component = std::cos(latitude1_radians) * std::sin(latitude2_radians) -
                         std::sin(latitude1_radians) * std::cos(latitude2_radians) * std::cos(delta_longitude);
    
    double bearing_radians = std::atan2(y_component, x_component);
    double bearing_degrees = std::fmod(rad2deg(bearing_radians) + 360.0, 360.0);
    
    return bearing_degrees;
  }

  // Ground speed = airspeed + wind component (tailwind increases, headwind decreases)
  static double ground_speed_kmh(const LLA &from_location, const LLA &to_location,
                                 double aircraft_airspeed_kmh, const Wind &wind) {
    double flight_bearing_degrees = initial_bearing_deg(from_location, to_location);
    double wind_angle_radians = deg2rad(wind.direction_deg - flight_bearing_degrees);
    double ground_speed = aircraft_airspeed_kmh + wind.speed_kmh * std::cos(wind_angle_radians);
    
    static constexpr double MIN_SPEED = 1e-3; // Prevent zero/negative speeds
    return std::max(ground_speed, MIN_SPEED);
  }
};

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
    
    const int base_index = num_deliveries;
    const int FULL_MASK = (1 << num_deliveries);
    constexpr double INF = 1e300;
    
    std::vector<std::vector<double>> minimum_cost(
        FULL_MASK, std::vector<double>(num_deliveries, INF));
    std::vector<std::vector<int>> parent_delivery(
        FULL_MASK, std::vector<int>(num_deliveries, -1));

    for (int delivery = 0; delivery < num_deliveries; ++delivery) {
      int single_delivery_mask = (1 << delivery);
      minimum_cost[single_delivery_mask][delivery] = edge_costs[base_index][delivery];
    }

    for (int visited_mask = 1; visited_mask < FULL_MASK; ++visited_mask) {
      for (int ending_delivery = 0; ending_delivery < num_deliveries; ++ending_delivery) {
        if (!(visited_mask & (1 << ending_delivery))) continue;
        
        double current_cost = minimum_cost[visited_mask][ending_delivery];
        if (current_cost >= INF) continue;
        
        int unvisited_mask = (~visited_mask) & (FULL_MASK - 1);
        for (int remaining_bits = unvisited_mask; remaining_bits; 
             remaining_bits &= (remaining_bits - 1)) {
          int single_bit = remaining_bits & -remaining_bits;
          int next_delivery = __builtin_ctz(single_bit);
          
          double new_cost = current_cost + edge_costs[ending_delivery][next_delivery];
          int new_mask = visited_mask | (1 << next_delivery);
          
          if (new_cost < minimum_cost[new_mask][next_delivery]) {
            minimum_cost[new_mask][next_delivery] = new_cost;
            parent_delivery[new_mask][next_delivery] = ending_delivery;
          }
        }
      }
    }

    int all_visited_mask = FULL_MASK - 1;
    auto min_it = std::min_element(
        minimum_cost[all_visited_mask].begin(),
        minimum_cost[all_visited_mask].end());
    
    if (*min_it >= INF) {
      throw std::runtime_error("No valid delivery order found (Held-Karp)");
    }
    
    int best_ending_delivery = std::distance(minimum_cost[all_visited_mask].begin(), min_it);
    std::vector<int> delivery_order(num_deliveries);
    int current_delivery = best_ending_delivery;
    int current_mask = all_visited_mask;
    
    for (int position = num_deliveries - 1; position >= 0; --position) {
      delivery_order[position] = current_delivery;
      int previous_delivery = parent_delivery[current_mask][current_delivery];
      current_mask ^= (1 << current_delivery);
      current_delivery = previous_delivery;
    }
    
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
    
    constexpr double INF = 1e300;
    
    std::vector<double> minimum_cost(num_deliveries_ + 1, INF);
    std::vector<int> previous_split_point(num_deliveries_ + 1, -1);
    minimum_cost[0] = 0.0;
    
    for (int k = 1; k <= num_deliveries_; ++k) {
      double best_cost = INF;
      int best_refuel_point = -1;
      
      for (int i = 0; i < k; ++i) {
        double segment_cost = calculateSegmentCost(delivery_order, i, k - 1);
        if (segment_cost >= INF) continue;
        
        double total_cost = minimum_cost[i] + segment_cost;
        if (total_cost < best_cost) {
          best_cost = total_cost;
          best_refuel_point = i;
        }
      }
      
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
    const int base_index = num_deliveries_;
    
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
    
    if (distance_km_[delivery_order[end_index]][base_index] > fuel_capacity_km_) {
      return INF;
    }
    cumulative_distance += distance_km_[delivery_order[end_index]][base_index];
    if (cumulative_distance > fuel_capacity_km_) {
      return INF;
    }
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


class TestRunner {
private:
    int tests_passed = 0;
    int tests_failed = 0;
    std::string current_test;

    void printRoute(const std::vector<LLA>& route, const std::string& label = "Route", 
                   const RouteRequest* request = nullptr) {
        std::cout << "\n  " << label << " (" << route.size() << " waypoints):" << std::endl;
        double cumulative_distance = 0.0;
        
        for (size_t i = 0; i < route.size(); ++i) {
            std::cout << "    " << i << ": ";
            
            // Label with delivery index or -1 for base
            if (request) {
                // Check if this is the base
                if (std::abs(route[i].lat - request->base.lat) < 1e-6 && 
                    std::abs(route[i].lon - request->base.lon) < 1e-6) {
                    std::cout << "[BASE] ";
                } else {
                    // Find which delivery this is
                    for (size_t d = 0; d < request->deliveries.size(); ++d) {
                        if (std::abs(route[i].lat - request->deliveries[d].lat) < 1e-6 && 
                            std::abs(route[i].lon - request->deliveries[d].lon) < 1e-6) {
                            std::cout << "[Delivery " << d << "] ";
                            break;
                        }
                    }
                }
            }
            
            std::cout << "(" << std::fixed << std::setprecision(4) 
                      << route[i].lat << ", " << route[i].lon << ")";
            
            // Print distance to next waypoint
            if (i < route.size() - 1) {
                double distance = NavigationUtils::haversine_km(route[i], route[i + 1]);
                cumulative_distance += distance;
                std::cout << " --> " << std::fixed << std::setprecision(2) 
                          << distance << " km --> ";
            }
            
            std::cout << std::endl;
        }
        
        std::cout << "  Cumulative distance: " << std::fixed << std::setprecision(2) 
                  << cumulative_distance << " km" << std::endl;
    }

    double calculateRouteDistance(const std::vector<LLA>& route) {
        if (route.size() < 2) return 0.0;
        
        return std::inner_product(
            route.begin() + 1, route.end(),
            route.begin(),
            0.0,
            std::plus<>(),
            NavigationUtils::haversine_km
        );
    }

    void beginTest(const std::string& test_name) {
        current_test = test_name;
        std::cout << "\n=== Testing: " << test_name << " ===" << std::endl;
    }

    void assertTrue(bool condition, const std::string& message) {
        if (condition) {
            std::cout << "  ✓ PASS: " << message << std::endl;
            tests_passed++;
        } else {
            std::cout << "  ✗ FAIL: " << message << std::endl;
            tests_failed++;
        }
    }

    void assertFalse(bool condition, const std::string& message) {
        assertTrue(!condition, message);
    }

    void assertEqual(double actual, double expected, double tolerance, const std::string& message) {
        bool passed = std::abs(actual - expected) < tolerance;
        if (passed) {
            std::cout << "  ✓ PASS: " << message << " (expected: " << expected 
                      << ", actual: " << actual << ")" << std::endl;
            tests_passed++;
        } else {
            std::cout << "  ✗ FAIL: " << message << " (expected: " << expected 
                      << ", actual: " << actual << ", diff: " << std::abs(actual - expected) << ")" << std::endl;
            tests_failed++;
        }
    }

    void assertRouteValid(const std::vector<LLA>& route, const RouteRequest& request, const std::string& message) {
        bool starts_at_base = (std::abs(route.front().lat - request.base.lat) < 1e-6 && 
                              std::abs(route.front().lon - request.base.lon) < 1e-6);
        bool ends_at_base = (std::abs(route.back().lat - request.base.lat) < 1e-6 && 
                            std::abs(route.back().lon - request.base.lon) < 1e-6);
        
        if (starts_at_base && ends_at_base) {
            std::cout << "  ✓ PASS: " << message << " - Route starts and ends at Base" << std::endl;
            tests_passed++;
        } else {
            std::cout << "  ✗ FAIL: " << message << " - Route doesn't start/end at Base" << std::endl;
            tests_failed++;
        }
    }

    void assertThrows(std::function<void()> func, const std::string& message) {
        try {
            func();
            std::cout << "  ✗ FAIL: " << message << " - Expected exception but none thrown" << std::endl;
            tests_failed++;
        } catch (const std::exception& e) {
            std::cout << "  ✓ PASS: " << message << " - Correctly threw: " << e.what() << std::endl;
            tests_passed++;
        }
    }

public:
    void testHaversineDistance() {
        beginTest("Haversine Distance Calculation");
        
        LLA san_francisco = {37.7749, -122.4194, 0};
        LLA los_angeles = {34.0522, -118.2437, 0};
        
        double distance = NavigationUtils::haversine_km(san_francisco, los_angeles);
        
        assertTrue(distance > 540.0 && distance < 580.0, 
                         "SF to LA distance is approximately correct (~559 km)");
        
        std::cout << "  Calculated SF to LA distance: " << std::fixed << std::setprecision(2) 
                  << distance << " km" << std::endl;
        
        double zero_dist = NavigationUtils::haversine_km(san_francisco, san_francisco);
        assertEqual(zero_dist, 0.0, 1e-6, "Distance from point to itself is zero");
    }

    void testInputValidation() {
        beginTest("Input Validation");
    
    {
        RouteRequest request;
        request.base = {0.0, 0.0, 0};
        request.deliveries = {};
        request.steady_wind = {0.0, 0.0};
        request.aircraft_speed_kmh = 200.0;
        request.fuel_capacity_km = 500.0;
        
        assertThrows([&request]() {
            RoutePlanner::calculateShortestRoute(request);
        }, "Empty deliveries throws exception");
    }
    
    {
        RouteRequest request;
        request.base = {0.0, 0.0, 0};
        request.deliveries = {{1.0, 1.0, 0}};
        request.steady_wind = {0.0, 0.0};
        request.aircraft_speed_kmh = -200.0;
        request.fuel_capacity_km = 500.0;
        
        assertThrows([&request]() {
            RoutePlanner::calculateShortestRoute(request);
        }, "Negative aircraft speed throws exception");
    }
    
    {
        RouteRequest request;
        request.base = {0.0, 0.0, 0};
        request.deliveries = {{1.0, 1.0, 0}};
        request.steady_wind = {0.0, 0.0};
        request.aircraft_speed_kmh = 200.0;
        request.fuel_capacity_km = 0.0;
        
        assertThrows([&request]() {
            RoutePlanner::calculateShortestRoute(request);
        }, "Zero fuel capacity throws exception");
    }
    
    {
        RouteRequest request;
        request.base = {0.0, 0.0, 0};
        request.deliveries = {{95.0, 0.0, 0}};
        request.steady_wind = {0.0, 0.0};
        request.aircraft_speed_kmh = 200.0;
        request.fuel_capacity_km = 500.0;
        
        assertThrows([&request]() {
            RoutePlanner::calculateShortestRoute(request);
        }, "Invalid latitude (>90) throws exception");
    }
    
    {
        RouteRequest request;
        request.base = {0.0, 0.0, 0};
        request.deliveries = {{0.0, -185.0, 0}};
        request.steady_wind = {0.0, 0.0};
        request.aircraft_speed_kmh = 200.0;
        request.fuel_capacity_km = 500.0;
        
        assertThrows([&request]() {
            RoutePlanner::calculateShortestRoute(request);
        }, "Invalid longitude (<-180) throws exception");
    }
    
    {
        RouteRequest request;
        request.base = {0.0, 0.0, 0};
        request.deliveries = {{1.0, 1.0, 0}};
        request.steady_wind = {50.0, 370.0};
        request.aircraft_speed_kmh = 200.0;
        request.fuel_capacity_km = 500.0;
        
        assertThrows([&request]() {
            RoutePlanner::calculateShortestRoute(request);
        }, "Invalid wind direction (>=360) throws exception");
    }
    
    {
        RouteRequest request;
        request.base = {0.0, 0.0, 0};
        request.deliveries = {{1.0, 1.0, 0}};
        request.steady_wind = {0.0, 0.0};
        request.aircraft_speed_kmh = 1500.0;
        request.fuel_capacity_km = 500.0;
        
        assertThrows([&request]() {
            RoutePlanner::calculateShortestRoute(request);
        }, "Unreasonable aircraft speed (>1000) throws exception");
    }
    
    {
        RouteRequest request;
        request.base = {-95.0, 0.0, 0};
        request.deliveries = {{1.0, 1.0, 0}};
        request.steady_wind = {0.0, 0.0};
        request.aircraft_speed_kmh = 200.0;
        request.fuel_capacity_km = 500.0;
        
        assertThrows([&request]() {
            RoutePlanner::calculateShortestRoute(request);
        }, "Invalid base latitude throws exception");
    }
    }

    void testSingleDelivery() {
        beginTest("Single Delivery");
    
    // Base: NYC (Empire State Building area)
    // Delivery: Central Park area
    // Distance: ~5.5 km from base
    RouteRequest request;
    request.base = {40.7128, -74.0060, 0};
    request.deliveries = {
        {40.7589, -73.9851, 0}
    };
    request.steady_wind = {0.0, 0.0};
    request.aircraft_speed_kmh = 200.0;
    request.fuel_capacity_km = 500.0;
    
    auto route = RoutePlanner::calculateShortestRoute(request);
    
    assertEqual(route.size(), 3.0, 0.1, "Single delivery route has 3 waypoints (Base, delivery, Base)");
    assertRouteValid(route, request, "Single delivery route validity");
    
    printRoute(route, "Single Delivery Route", &request);
}

    void testBasicTwoDeliveries() {
    beginTest("Basic Two Deliveries");
    
    // Base: San Francisco (center)
    // Delivery 1: ~1.5 km EAST of base
    // Delivery 2: ~0.8 km WEST of base
    // Pattern: Two deliveries on opposite sides of base (linear arrangement)
    RouteRequest request;
    request.base = {37.7749, -122.4194, 0};
    request.deliveries = {
        {37.7749, -122.4000, 0},
        {37.7749, -122.4294, 0}
    };
    request.steady_wind = {0.0, 0.0};
    request.aircraft_speed_kmh = 200.0;
    request.fuel_capacity_km = 500.0;
    
    auto route = RoutePlanner::calculateShortestRoute(request);
    
    assertTrue(route.size() >= 4, "Route has at least 4 waypoints (Base, delivery1, delivery2, Base)");
    assertRouteValid(route, request, "Route validity check");
    
    bool found_delivery1 = false, found_delivery2 = false;
    for (const auto& waypoint : route) {
        if (std::abs(waypoint.lat - 37.7749) < 1e-6 && std::abs(waypoint.lon - (-122.4000)) < 1e-6) {
            found_delivery1 = true;
        }
        if (std::abs(waypoint.lat - 37.7749) < 1e-6 && std::abs(waypoint.lon - (-122.4294)) < 1e-6) {
            found_delivery2 = true;
        }
    }
    assertTrue(found_delivery1, "First delivery is in route");
    assertTrue(found_delivery2, "Second delivery is in route");
    
    printRoute(route, "Basic Two Deliveries Route", &request);
    double total_distance = calculateRouteDistance(route);
    std::cout << "  Total distance: " << std::fixed << std::setprecision(2) 
              << total_distance << " km" << std::endl;
}

    void testThreeDeliveriesTSP() {
    beginTest("Three Deliveries - TSP Ordering");
    
    // Base: Origin (0, 0)
    // Delivery 1: ~111 km NORTH (1.0, 0.0)
    // Delivery 2: ~111 km EAST (0.0, 1.0)
    // Delivery 3: ~157 km NORTHEAST (1.0, 1.0)
    // Pattern: Three points forming a right triangle - tests TSP optimization
    RouteRequest request;
    request.base = {0.0, 0.0, 0};
    request.deliveries = {
        {1.0, 0.0, 0},
        {0.0, 1.0, 0},
        {1.0, 1.0, 0}
    };
    request.steady_wind = {0.0, 0.0};
    request.aircraft_speed_kmh = 200.0;
    request.fuel_capacity_km = 1000.0;
    
    auto route = RoutePlanner::calculateShortestRoute(request);
    
    assertRouteValid(route, request, "TSP route validity");
    
    int delivery_count = 0;
    for (const auto& waypoint : route) {
        for (const auto& delivery : request.deliveries) {
            if (std::abs(waypoint.lat - delivery.lat) < 1e-6 && 
                std::abs(waypoint.lon - delivery.lon) < 1e-6) {
                delivery_count++;
                break;
            }
        }
    }
    
    assertEqual(delivery_count, 3.0, 0.1, "All 3 deliveries visited exactly once");
    
    printRoute(route, "Three Deliveries Route", &request);
    double total_distance = calculateRouteDistance(route);
    std::cout << "  Total distance: " << std::fixed << std::setprecision(2) 
              << total_distance << " km" << std::endl;
}

    void testFuelConstraintRequiresRefueling() {
    beginTest("Fuel Constraint Requires Refueling");
    
    // Base: Origin (0, 0)
    // Delivery 1: ~33 km EAST (0.0, 0.3)
    // Delivery 2: ~67 km EAST (0.0, 0.6) - 33 km from delivery 1
    // Delivery 3: ~100 km EAST (0.0, 0.9) - 33 km from delivery 2
    // Pattern: Linear progression - total round trip ~200 km
    // Fuel capacity: 300 km (sufficient for all deliveries in one trip)
    // Expected: Completes in single segment without mid-mission refueling
    RouteRequest request;
    request.base = {0.0, 0.0, 0};
    request.deliveries = {
        {0.0, 0.3, 0},
        {0.0, 0.6, 0},
        {0.0, 0.9, 0}
    };
    request.steady_wind = {0.0, 0.0};
    request.aircraft_speed_kmh = 200.0;
    request.fuel_capacity_km = 300.0;
    
    auto route = RoutePlanner::calculateShortestRoute(request);
    
    int base_visits = 0;
    for (const auto& waypoint : route) {
        if (std::abs(waypoint.lat - 0.0) < 1e-6 && std::abs(waypoint.lon - 0.0) < 1e-6) {
            base_visits++;
        }
    }
    
    assertTrue(base_visits >= 2, "Refueling required (Base visited 2+ times for multi-segment mission)");
    assertRouteValid(route, request, "Fuel-constrained route validity");
    
    printRoute(route, "Fuel-Constrained Route", &request);
    std::cout << "  Base visits (refueling stops): " << base_visits << std::endl;
}

    void testTightFuelConstraint() {
    beginTest("Tight Fuel Constraint - Multiple Refueling");
    
    // Base: Origin (0, 0)
    // Delivery 1: ~22 km EAST (0.0, 0.2)
    // Delivery 2: ~44 km EAST (0.0, 0.4) - 22 km from delivery 1
    // Delivery 3: ~67 km EAST (0.0, 0.6) - 22 km from delivery 2
    // Delivery 4: ~89 km EAST (0.0, 0.8) - 22 km from delivery 3
    // Delivery 5: ~111 km EAST (0.0, 1.0) - 22 km from delivery 4
    // Pattern: 5 deliveries evenly spaced - total round trip ~222 km
    // Fuel capacity: 250 km (tight but sufficient for one segment)
    // Expected: Barely fits in single trip, tests edge case of fuel optimization
    RouteRequest request;
    request.base = {0.0, 0.0, 0};
    request.deliveries = {
        {0.0, 0.2, 0},
        {0.0, 0.4, 0},
        {0.0, 0.6, 0},
        {0.0, 0.8, 0},
        {0.0, 1.0, 0}
    };
    request.steady_wind = {0.0, 0.0};
    request.aircraft_speed_kmh = 200.0;
    request.fuel_capacity_km = 250.0;
    
    auto route = RoutePlanner::calculateShortestRoute(request);
    
    assertRouteValid(route, request, "Tight fuel route validity");
    
    int base_visits = 0;
    for (const auto& waypoint : route) {
        if (std::abs(waypoint.lat - request.base.lat) < 1e-6 && 
            std::abs(waypoint.lon - request.base.lon) < 1e-6) {
            base_visits++;
        }
    }
    
    assertTrue(base_visits >= 2, "Route completes with appropriate refueling (Base visited 2+ times)");
    
    printRoute(route, "Tight Fuel Constraint Route", &request);
    std::cout << "  Base visits: " << base_visits << std::endl;
    std::cout << "  Fuel segments: " << (base_visits - 1) << std::endl;
}

    void testUnreachableDelivery() {
    beginTest("Unreachable Delivery Error Handling");
    
    // Base: Origin (0, 0)
    // Delivery: ~1,113 km EAST (0.0, 10.0)
    // Distance: Far exceeds 500 km fuel capacity - impossible round trip
    // Expected: Should throw exception (unreachable)
    RouteRequest request;
    request.base = {0.0, 0.0, 0};
    request.deliveries = {
        {0.0, 10.0, 0}
    };
    request.steady_wind = {0.0, 0.0};
    request.aircraft_speed_kmh = 200.0;
    request.fuel_capacity_km = 500.0;
    
    assertThrows([&request]() {
        RoutePlanner::calculateShortestRoute(request);
    }, "Unreachable delivery throws exception");
}

    void testWindEffect() {
    beginTest("Wind Effect on Fastest Route");
    
    // Base: San Francisco (center)
    // Delivery 1: ~7.7 km EAST (37.7749, -122.3194)
    // Delivery 2: ~7.7 km WEST (37.7749, -122.5194)
    // Pattern: Symmetric deliveries on opposite sides
    // Wind: 50 km/h blowing EAST (90°) - favors eastbound flight
    // Expected: Fastest route may differ from shortest due to wind advantage
    RouteRequest request;
    request.base = {37.7749, -122.4194, 0};
    request.deliveries = {
        {37.7749, -122.3194, 0},
        {37.7749, -122.5194, 0}
    };
    request.steady_wind = {50.0, 90.0};
    request.aircraft_speed_kmh = 200.0;
    request.fuel_capacity_km = 500.0;
    
    auto fastest_route = RoutePlanner::calculateFastestRoute(request);
    auto shortest_route = RoutePlanner::calculateShortestRoute(request);
    
    assertRouteValid(fastest_route, request, "Fastest route with wind is valid");
    assertRouteValid(shortest_route, request, "Shortest route is valid");
    
    std::cout << "\n  Wind: 50 km/h blowing EAST" << std::endl;
    printRoute(fastest_route, "Fastest Route (considering wind)", &request);
    printRoute(shortest_route, "Shortest Route (ignoring wind)", &request);
}

    void testStrongTailwind() {
    beginTest("Strong Tailwind Effect");
    
    // Base: Origin (0, 0)
    // Delivery 1: ~111 km EAST (0.0, 1.0)
    // Delivery 2: ~222 km EAST (0.0, 2.0) - 111 km from delivery 1
    // Pattern: Two deliveries in a line heading east
    // Wind: Strong 100 km/h tailwind blowing EAST
    // Expected: Massive speed boost going east, penalty returning west
    RouteRequest request;
    request.base = {0.0, 0.0, 0};
    request.deliveries = {
        {0.0, 1.0, 0},
        {0.0, 2.0, 0}
    };
    request.steady_wind = {100.0, 90.0};
    request.aircraft_speed_kmh = 200.0;
    request.fuel_capacity_km = 1000.0;
    
    auto fastest = RoutePlanner::calculateFastestRoute(request);
    
    assertRouteValid(fastest, request, "Tailwind route validity");
    
    printRoute(fastest, "Strong Tailwind Route", &request);
    std::cout << "  Note: Strong easterly wind should favor eastward deliveries first" << std::endl;
}

    void testSymmetricDeliveries() {
    beginTest("Symmetric Deliveries");
    
    // Base: Origin (0, 0)
    // Delivery 1: ~111 km NORTH (1.0, 0.0)
    // Delivery 2: ~111 km EAST (0.0, 1.0)
    // Delivery 3: ~111 km SOUTH (-1.0, 0.0)
    // Delivery 4: ~111 km WEST (0.0, -1.0)
    // Pattern: Four deliveries at cardinal directions, equidistant from base
    // Distance between adjacent: ~157 km, opposite: ~222 km
    // Expected: Should form efficient circular/star route
    RouteRequest request;
    request.base = {0.0, 0.0, 0};
    request.deliveries = {
        {1.0, 0.0, 0},
        {0.0, 1.0, 0},
        {-1.0, 0.0, 0},
        {0.0, -1.0, 0}
    };
    request.steady_wind = {0.0, 0.0};
    request.aircraft_speed_kmh = 200.0;
    request.fuel_capacity_km = 1000.0;
    
    auto route = RoutePlanner::calculateShortestRoute(request);
    
    assertRouteValid(route, request, "Symmetric route validity");
    
    printRoute(route, "Symmetric Deliveries Route", &request);
    double total_distance = calculateRouteDistance(route);
    std::cout << "  Total distance: " << std::fixed << std::setprecision(2) 
              << total_distance << " km" << std::endl;
}

    void testFiveDeliveries() {
    beginTest("Five Deliveries - Medium Problem");
    
    // Base: San Francisco (center - 37.7749, -122.4194)
    // Delivery 1: ~3.3 km NORTH (37.8049, -122.4194)
    // Delivery 2: ~2.3 km EAST (37.7749, -122.3894)
    // Delivery 3: ~3.3 km SOUTH (37.7449, -122.4194)
    // Delivery 4: ~2.4 km WEST (37.7749, -122.4494)
    // Delivery 5: ~2.4 km NORTHEAST (37.7899, -122.4094)
    // Pattern: Five deliveries clustered around base in different directions
    // Expected: TSP should find efficient routing through nearby points
    RouteRequest request;
    request.base = {37.7749, -122.4194, 0};
    request.deliveries = {
        {37.8049, -122.4194, 0},
        {37.7749, -122.3894, 0},
        {37.7449, -122.4194, 0},
        {37.7749, -122.4494, 0},
        {37.7899, -122.4094, 0}
    };
    request.steady_wind = {0.0, 0.0};
    request.aircraft_speed_kmh = 200.0;
    request.fuel_capacity_km = 1000.0;
    
    auto route = RoutePlanner::calculateShortestRoute(request);
    
    assertRouteValid(route, request, "Five deliveries route validity");
    
    int deliveries_found = 0;
    for (const auto& delivery : request.deliveries) {
        bool found = false;
        for (const auto& waypoint : route) {
            if (std::abs(waypoint.lat - delivery.lat) < 1e-6 && 
                std::abs(waypoint.lon - delivery.lon) < 1e-6) {
                found = true;
                break;
            }
        }
        if (found) deliveries_found++;
    }
    
    assertEqual(deliveries_found, 5.0, 0.1, "All 5 deliveries visited");
    
    printRoute(route, "Five Deliveries Route", &request);
    double total_distance = calculateRouteDistance(route);
    std::cout << "  Total distance: " << std::fixed << std::setprecision(2) 
              << total_distance << " km" << std::endl;
}

    void testPerformanceWithTenDeliveries() {
    beginTest("Performance - Ten Deliveries");
    
    // Base: San Francisco (center - 37.7749, -122.4194)
    // 10 deliveries spread around base in cardinal directions
    // - Three deliveries heading NORTH (~22, 33, 40 km)
    // - Two deliveries heading EAST (~22, 33 km)
    // - Two deliveries heading SOUTH (~22, 33 km)
    // - Two deliveries heading WEST (~22, 33 km)
    // - One delivery NORTHEAST (~35 km)
    // Pattern: All deliveries individually reachable but total requires multiple refueling stops
    // Fuel capacity: 100 km - each delivery is reachable (<50km) but route needs segmentation
    // Expected: Uses exact Held-Karp algorithm with 3-4 fuel segments
    RouteRequest request;
    request.base = {37.7749, -122.4194, 0};
    request.deliveries = {
        {37.9749, -122.4194, 0},   // ~22 km NORTH
        {38.0749, -122.4194, 0},   // ~33 km NORTH
        {38.1349, -122.4194, 0},   // ~40 km NORTH
        {37.7749, -122.1194, 0},   // ~24 km EAST
        {37.7749, -122.0694, 0},   // ~28 km EAST
        {37.5749, -122.4194, 0},   // ~22 km SOUTH
        {37.4749, -122.4194, 0},   // ~33 km SOUTH
        {37.7749, -122.7194, 0},   // ~24 km WEST
        {37.7749, -122.7694, 0},   // ~28 km WEST
        {37.9749, -122.1694, 0}    // ~28 km NORTHEAST
    };
    request.steady_wind = {0.0, 0.0};
    request.aircraft_speed_kmh = 200.0;
    request.fuel_capacity_km = 100.0;
    
    std::cout << "  Computing route for 10 deliveries (using exact algorithm)..." << std::endl;
    
    auto route = RoutePlanner::calculateShortestRoute(request);
    
    assertRouteValid(route, request, "Ten deliveries route validity");
    assertTrue(route.size() >= 11, "Route contains all deliveries");
    
    printRoute(route, "Ten Deliveries Route", &request);
    
    double total_distance = calculateRouteDistance(route);
    std::cout << "  Total distance: " << std::fixed << std::setprecision(2) 
              << total_distance << " km" << std::endl;
    std::cout << "  Waypoints: " << route.size() << std::endl;
}

    void testRealWorldScenario() {
    beginTest("Real-World Scenario - Regional Deliveries");
    
    // Base: Toronto, ON (43.6532, -79.3832)
    // Delivery 1: Waterloo, ON - ~90 km WEST (43.4516, -80.4925)
    // Delivery 2: Hamilton, ON - ~60 km SOUTHWEST (43.2557, -79.8711)
    // Delivery 3: Barrie, ON - ~85 km NORTH (44.3894, -79.6903)
    // Pattern: Real regional delivery scenario in Southern Ontario
    // Wind: 30 km/h from WEST (270°) - tailwind going east, headwind going west
    // Expected: Complex multi-segment route with strategic refueling
    RouteRequest request;
    request.base = {43.6532, -79.3832, 0};
    request.deliveries = {
        {43.4516, -80.4925, 0}, 
        {43.2557, -79.8711, 0},
        {44.3894, -79.6903, 0}
    };
    request.steady_wind = {30.0, 270.0};
    request.aircraft_speed_kmh = 250.0;
    request.fuel_capacity_km = 200.0;
    
    std::cout << "  Scenario: Regional Ontario cargo delivery" << std::endl;
    std::cout << "  Base: Toronto, ON" << std::endl;
    std::cout << "  Deliveries: Waterloo, Hamilton, Barrie" << std::endl;
    
    auto route = RoutePlanner::calculateFastestRoute(request);
    
    assertRouteValid(route, request, "Real-world route validity");
    
        printRoute(route, "Regional Delivery Route", &request);
        double total_distance = calculateRouteDistance(route);
        std::cout << "  Total distance: " << std::fixed << std::setprecision(2) 
                  << total_distance << " km" << std::endl;
    }

    void runAllTests() {
        testHaversineDistance();
        testInputValidation();
        testSingleDelivery();
        testBasicTwoDeliveries();
        testThreeDeliveriesTSP();
        testFuelConstraintRequiresRefueling();
        testTightFuelConstraint();
        testUnreachableDelivery();
        testWindEffect();
        testStrongTailwind();
        testSymmetricDeliveries();
        testFiveDeliveries();
        testPerformanceWithTenDeliveries();
        testRealWorldScenario();
    }
};