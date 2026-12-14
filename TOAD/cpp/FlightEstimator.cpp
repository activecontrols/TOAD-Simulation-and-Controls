#include "matlab_funcs.h"

Matrix15_15 FlightStateTransitionMat(Vector3 accel, Vector3 gyro, Matrix3_3 R_b2i) {
  // Error state: [dtheta(0:2), dr(3:5), dv(6:8), dbg(9:11), unused(12:14)]
  Matrix15_15 F = Matrix15_15::Zero();
  F.block<3, 3>(0, 0) = -zetaCross(gyro);
  F.block<3, 3>(0, 9) = -Matrix3_3::Identity();
  F.block<3, 3>(3, 6) = Matrix3_3::Identity();
  F.block<3, 3>(6, 0) = -R_b2i * zetaCross(accel);
  return F;
}

Vector19 FlightEstimator(Vector19 x_est, constantsASTRA_t constantsASTRA, Vector15 z, float dT, Matrix15_15 &P, bool new_mag_packet, bool new_gps_packet) {
  // M-EKF Implementation (Decoupled Yaw-Only Mag, mag_bias held 0)
  // Remove bias from IMU (mag_bias held 0 to prevent EDF EMI lock-in)
  z.segment<3>(0) = z.segment<3>(0) - x_est.segment<3>(13);
  z.segment<3>(3) = z.segment<3>(3) - x_est.segment<3>(10);
  float S = fmaxf(z.segment<3>(6).norm(), 1e-4f);
  z.segment<3>(6) = z.segment<3>(6) / S;

  // Extract quaternion
  Vector15 dx = Vector15::Zero();
  Vector4 q = x_est.segment<4>(0);
  float gyro_norm = z.segment<3>(3).norm();
  if (gyro_norm < 1e-5f || dT == 0.0f) {
    x_est.segment<4>(0) = q;
  } else {
    float half_angle = gyro_norm * dT * 0.5f;
    Vector4 delta_q;
    delta_q << cosf(half_angle), (z.segment<3>(3) / gyro_norm) * sinf(half_angle);
    x_est.segment<4>(0) = HamiltonianProd(q) * delta_q;
  }
  q = x_est.segment<4>(0) / x_est.segment<4>(0).norm();

  // A-priori quaternion estimate and rotation matrix
  q.normalize();
  Matrix3_3 R_b2i = quatRot(q).transpose();

  // GPS velocity and position correction
  Vector3 rGPS = (Vector3() << 0.0f, 0.0f, 0.31f).finished();
  z.segment<3>(12) = z.segment<3>(12) - R_b2i * z.segment<3>(3).cross(rGPS);
  z.segment<3>(9) = z.segment<3>(9) - R_b2i * rGPS;

  // State Transition Matrix
  Matrix15_15 F = FlightStateTransitionMat(z.segment<3>(0), z.segment<3>(3), R_b2i);

  // Propagate rest of state using IMU (hold mag_bias at 0)
  x_est.segment<3>(7) = x_est.segment<3>(7) + (R_b2i * z.segment<3>(0) - (Vector3() << 0.0f, 0.0f, constantsASTRA.g).finished()) * dT;
  x_est.segment<3>(4) = x_est.segment<3>(4) + x_est.segment<3>(7) * dT;
  x_est.segment<3>(16).setZero();

  // Discrete STM
  Matrix15_15 Phi = matrixExpPade6<Matrix15_15>(F * dT);

  // Extract Matrices
  Matrix18_18 Q_full = Q_gen(dT);
  Matrix15_15 Q = Matrix15_15::Zero();
  Q.block<12, 12>(0, 0) = Q_full.block<12, 12>(0, 0);

  // Process Noise Covariance and a-priori propagation step
  P = Phi * P * Phi.transpose() + Q;
  Matrix15_15 p_new = (P + P.transpose()) / 2.0f;
  P = p_new;

  // Decoupled Yaw-Only Magnetometer Update (immune to EDF tilt/inclination EMI)
  if (new_mag_packet) {
    Vector3 m_I_meas = R_b2i * z.segment<3>(6);
    float m_horiz = fmaxf(constantsASTRA.mag.head<2>().norm(), 1e-4f);
    float y_psi = atan2f(m_I_meas(0) * constantsASTRA.mag(1) - m_I_meas(1) * constantsASTRA.mag(0),
                         m_I_meas(0) * constantsASTRA.mag(0) + m_I_meas(1) * constantsASTRA.mag(1));

    // Scalar yaw measurement matrix: H_psi = [R_b2i.row(2), 0...0]
    Eigen::Matrix<float, 1, 15> H = Eigen::Matrix<float, 1, 15>::Zero();
    H.block<1, 3>(0, 0) = R_b2i.row(2);

    // Yaw angular mag variance with generous EMI disturbance allowance (0.30 rad)
    float sigma_m = 0.009f;
    float sigma_dist_rad = 0.30f;
    float ratio = sigma_m / S;
    float sigma_u2 = ratio * ratio + sigma_dist_rad * sigma_dist_rad;
    float R_psi = sigma_u2 / (m_horiz * m_horiz);

    // A priori covariance and scalar Kalman gain
    float S_innov = (H * P * H.transpose())(0, 0) + R_psi;
    Vector15 L = (P * H.transpose()) / S_innov;
    L.segment<3>(12).setZero();

    Matrix15_15 ILH = Matrix15_15::Identity() - L * H;
    P = ILH * P * ILH.transpose() + R_psi * (L * L.transpose());
    Matrix15_15 p_new_gain = (P + P.transpose()) / 2.0f;
    P = p_new_gain;
    dx = dx + L * y_psi;
  }

  // GPS Update
  if (new_gps_packet) {
    // Measurement matrix
    Matrix6_15 H = Matrix6_15::Zero();
    H.block<3, 3>(0, 0) = -R_b2i * zetaCross(rGPS);
    H.block<3, 3>(0, 3) = Matrix3_3::Identity();
    H.block<3, 3>(3, 0) = -R_b2i * zetaCross(z.segment<3>(3).cross(rGPS));
    H.block<3, 3>(3, 6) = Matrix3_3::Identity();
    H.block<3, 3>(3, 9) = R_b2i * zetaCross(rGPS);

    // Measurement Covariance Matrix (Dec 8 Golden Config)
    Matrix6_6 R_gps = Matrix6_6::Zero();
    R_gps.diagonal() << 0.05f, 0.05f, 0.20f, 0.05f, 0.05f, 0.35f;

    // A priori covariance and Kalman gain
    Matrix15_6 L = P * H.transpose() * (H * P * H.transpose() + R_gps).inverse();
    L.block<3, 6>(12, 0).setZero();

    // Predicted measurements
    Vector6 z_hat;
    z_hat << x_est.segment<3>(4), x_est.segment<3>(7);

    // Kalman Gain Weighting based on predicted GPS
    Matrix15_15 ILH = (Matrix15_15::Identity() - L * H);
    P = ILH * P * ILH.transpose() + L * R_gps * L.transpose();
    Matrix15_15 p_new_gps = (P + P.transpose()) / 2.0f;
    P = p_new_gps;
    Vector6 residual = (z.segment<6>(9) - z_hat) - H * dx;
    Vector15 inn = L * residual;
    dx = dx + inn;
  }

  // Update full-state estimates (12 active states; mag_bias remains 0)
  Vector4 dq = (Vector4() << 1.0f, dx.segment<3>(0) / 2.0f).finished();
  dq.normalize();

  Vector4 q_nom = HamiltonianProd(q) * dq;
  q_nom.normalize();
  x_est.segment<4>(0) = q_nom;
  x_est.segment<9>(4) = x_est.segment<9>(4) + dx.segment<9>(3);
  x_est.segment<3>(16).setZero();
  return x_est;
}
