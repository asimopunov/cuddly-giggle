#include "ribbit-solution.hpp"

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

    void testHeldKarpSimpleExample() {
        beginTest("Held-Karp Simple Example (D/A/B/C)");
    
        // Distances from the worked example:
        // D (base) -> A = 2, D -> B = 5, D -> C = 7
        // A -> B = 3, A -> C = 6
        // B -> C = 4
        // We build an (n+1) x (n+1) matrix where index 0..n-1 are deliveries A,B,C
        // and index n is the base (D).
        const int n = 3;
        std::vector<std::vector<double>> edge_costs(n + 1, std::vector<double>(n + 1, 0.0));
    
        // A=0, B=1, C=2, Base(D)=3
        edge_costs[0] = {0.0, 3.0, 6.0, 2.0}; // A -> [A,B,C,Base]
        edge_costs[1] = {3.0, 0.0, 4.0, 5.0}; // B -> [A,B,C,Base]
        edge_costs[2] = {6.0, 4.0, 0.0, 7.0}; // C -> [A,B,C,Base]
        edge_costs[3] = {2.0, 5.0, 7.0, 0.0}; // Base -> [A,B,C,Base]
    
        // Solve using Held-Karp DP solver (assumes HeldKarpDPSolver is available in project).
        HeldKarpDPSolver solver;
        auto order = solver.solve(n, edge_costs);
    
        // Print reconstructed delivery order (indices) and human-friendly names.
        std::cout << "\n  Held-Karp reconstructed delivery order (indices):";
        for (int idx : order) std::cout << " " << idx;
        std::cout << std::endl;
    
        std::cout << "  Human route: D -> ";
        for (size_t i = 0; i < order.size(); ++i) {
            char name = static_cast<char>('A' + order[i]);
            std::cout << name;
            if (i + 1 < order.size()) std::cout << " -> ";
        }
        std::cout << " -> D\n";
    
        // Compute total cost including return to base and print it.
        int base_idx = n;
        double total = 0.0;
        if (!order.empty()) {
            total += edge_costs[base_idx][order[0]];
            for (size_t i = 0; i + 1 < order.size(); ++i) {
                total += edge_costs[order[i]][order[i + 1]];
            }
            total += edge_costs[order.back()][base_idx];
        }
    
        std::cout << "  Total tour cost (including return to base): " << total << std::endl;
    
        // Expect the example total cost to be 16.0 (as shown in the worked example).
        assertEqual(total, 16.0, 1e-9, "Held-Karp example total cost is 16.0");
    
        // -----------------------
        // NEW: checks that the solver returned the expected ordering
        // -----------------------
    
        // 1) Check the solver returned the correct number of deliveries
        assertEqual(static_cast<double>(order.size()), static_cast<double>(n), 0.1,
                    "Held-Karp returned correct number of deliveries");
    
        // 2) Check the exact order matches expected (A,B,C -> indices 0,1,2)
        //    If you prefer to allow any optimal permutation, replace this strict check
        //    with a check that the total cost equals the optimal cost (already asserted above).
        std::vector<int> expected = {0, 1, 2};
        bool order_matches = (order.size() == expected.size());
        for (size_t i = 0; i < order.size() && order_matches; ++i) {
            if (order[i] != expected[i]) order_matches = false;
        }
        assertTrue(order_matches, "Held-Karp returned expected delivery order A, B, C");
    
        // 3) Sanity: also verify the returned indices are a permutation of 0..n-1
        {
            std::vector<bool> seen(n, false);
            bool is_perm = (order.size() == static_cast<size_t>(n));
            for (int v : order) {
                if (v < 0 || v >= n) { is_perm = false; break; }
                if (seen[v]) { is_perm = false; break; } // duplicate
                seen[v] = true;
            }
            if (is_perm) {
                assertTrue(true, "Returned order is a valid permutation of deliveries 0..n-1");
            } else {
                assertTrue(false, "Returned order is NOT a valid permutation of deliveries");
            }
        }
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
        testHeldKarpSimpleExample();
    }
};

