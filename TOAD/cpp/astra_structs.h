#pragma once
// TODO - invert this dependency, put size constants here
#include "ASTRA_Trajectory_Data.h"
// Compatibility with MEX, Windows MSVC (MATLAB mex) does not support GCC's
// __attribute__((__packed__)). On Teensy/GCC, _MSC_VER is undefined so packing stays identical to flight firmware.
#if defined(_MSC_VER)
#define __packed
#else
#define __packed __attribute__((__packed__)) // patch this in on all platforms
#endif

// this file contains shared structs for use across the embedded code and UI

struct GPS_Point {
  float north; // meters
  float west;  // meters
  float up;    // meters
};

struct GPS_Velocity {
  float north; // m/s velocity north
  float west;  // m/s velocity west
  float up;    // m/s velocity up
};

struct __packed IMU_State {
  float accel_x;
  float accel_y;
  float accel_z;

  float gyro_yaw;
  float gyro_pitch;
  float gyro_roll;
};

struct __packed MAG_State {
  float mag_x;
  float mag_y;
  float mag_z;
};

struct __packed GPS_State {
  GPS_Point pos;
  GPS_Velocity vel;
};

struct Controller_Input {
  // System Status
  bool GND_val;
  bool new_mag_packet;
  bool new_gps_packet;

  // Sensor Inputs
  IMU_State imu;
  MAG_State mag;
  GPS_State gps;

  // Trajectory Inputs
  float X_trg[Trajectory::TRAJ_NUM_STATES];
  float U_ff[Trajectory::TRAJ_NUM_INPUTS];
};

struct Controller_X_Est {
  float q_vec_w;
  float q_vec_x;
  float q_vec_y;
  float q_vec_z;
  float est_pos_north;
  float est_pos_west;
  float est_pos_up;
  float est_vel_north;
  float est_vel_west;
  float est_vel_up;
  float gyro_bias_yaw;
  float gyro_bias_pitch;
  float gyro_bias_roll;
  float accel_bias_x;
  float accel_bias_y;
  float accel_bias_z;
  float mag_bias_x;
  float mag_bias_y;
  float mag_bias_z;
};

struct Controller_Internals {
  Controller_X_Est x_est;
  float dnf_out[9];
  float I_trans[3];
  float AccelTarget[3];
  float TargetAtt[4];
  float disturbance[6];
};

struct Controller_Output {
  float thrust_N;
  float roll_rad_sec_squared;
  float gimbal_pitch_deg;
  float gimbal_yaw_deg;
};

// telemetry packet sent by vehicle to the UI
// also used by the UI save format
struct telemetry_packet_t {
  Controller_Input ci;
  Controller_X_Est x_est;
  Controller_Output co;

  float elapsed_time;
  bool flight_armed;
  float thrust_perc;
  float diffy_perc;
  int rtk_status;
  float gps_hor_prec;
  float gps_ver_prec;
  int gps_sat_count;
};
