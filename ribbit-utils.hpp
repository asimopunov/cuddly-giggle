#pragma once

#include <algorithm>
#include <cmath>


namespace NavigationUtils {

  struct LLA {
  double lat;  // degrees [-90, 90]
  double lon;  // degrees [-180, 180]
  double alt;  // meters
  };

  struct Wind {
  double speed_kmh;
  double direction_deg;  // 0° = North, 90° = East
  };

  inline double deg2rad(double degrees) { 
    return degrees * M_PI / 180.0; 
  }
  
  inline double rad2deg(double radians) { 
    return radians * 180.0 / M_PI; 
  }
  
  // Haversine formula: great circle distance on Earth's surface
  inline double haversine_km(const LLA &from_location, const LLA &to_location) {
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
  inline double initial_bearing_deg(const LLA &from_location, const LLA &to_location) {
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
  inline double ground_speed_kmh(const LLA &from_location, const LLA &to_location,
                                 double aircraft_airspeed_kmh, const Wind &wind) {
    double flight_bearing_degrees = initial_bearing_deg(from_location, to_location);
    double wind_angle_radians = deg2rad(wind.direction_deg - flight_bearing_degrees);
    double ground_speed = aircraft_airspeed_kmh + wind.speed_kmh * std::cos(wind_angle_radians);
    
    static constexpr double MIN_SPEED = 1e-3; // Prevent zero/negative speeds
    return std::max(ground_speed, MIN_SPEED);
  }
}


