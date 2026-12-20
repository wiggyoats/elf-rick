// Mirror of ccarbon (JULES): molecular-mass ratios of CO2 and O2 to air.
#pragma once

namespace lfric::physics::ccarbon {

constexpr double m_air = 28.966, epco2 = 1.5194, m_water = 18.01528, m_co2 = m_air * epco2, m_carbon = 12.0,
                 epo2 = 1.106;

}  // namespace lfric::physics::ccarbon
