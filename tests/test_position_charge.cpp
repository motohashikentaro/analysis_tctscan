#include "support/legacy_pulse_charge.h"
#include "propagation_analyzer.h"
#include <cstdlib>
#include <iostream>

using namespace tctscan;
void Check(bool ok, const char* message) {
    if(!ok) {std::cerr<<message<<'\n'; std::exit(1);}
}
void Near(double value, double expected, const char* message) {
    Check(std::abs(value-expected)<1e-8, message);
}
Waveform Triangle(double amplitude, double half_width=1, double offset=.13) {
    std::vector<double> v;
    for(int i=0; i<=120; ++i) {
        const double t=47+i*.1;
        v.push_back(offset-amplitude*1e-3*std::max(0.,1-std::abs(t-53)/half_width));
    }
    return MakeWaveform(47e-9,.1e-9,v);
}
int main() {
    FeatureCondition condition;
    auto noisy = Triangle(100);
    for(size_t i=10; i<=40; ++i) noisy.voltage_v[i] += (i%2 ? .001 : -.001);
    const auto feature = ExtractWaveformFeature(noisy, condition);
    const auto charge_feature = position_check::Extract(noisy, condition, quality_defaults::kMinAmplitudeMv);
    const auto timing = AnalyzeCfd(noisy, condition, {});
    double mean=0, ss=0;
    for(size_t i=10; i<=40; ++i) mean += noisy.voltage_v[i]*1e3/31;
    for(size_t i=10; i<=40; ++i) ss += std::pow(noisy.voltage_v[i]*1e3-mean, 2);
    Near(feature.noise_rms_mv, std::sqrt(ss/30), "Inclusive baseline noise oracle");
    Near(charge_feature.noise, feature.noise_rms_mv, "Position uses common baseline noise");
    Near(timing.noise_rms_mv, feature.noise_rms_mv, "Timing uses common baseline noise");
    auto f=position_check::Extract(Triangle(100),condition,15);
    Check(f.status=="ok" && f.charge_status=="ok","Triangle must pass");
    Near(f.left,52.15,"Left threshold crossing");
    Near(f.right,53.85,"Right threshold crossing");
    Near(f.above,72.25,"Triangle area above threshold");
    Near(f.pedestal,25.5,"Rectangular pedestal");
    Near(f.charge,97.75,"Truncated triangle integral");
    f=position_check::Extract(Triangle(100),condition,quality_defaults::kChargeThresholdMv);
    const double threshold=quality_defaults::kChargeThresholdMv;
    Near(f.charge,100*(1-std::pow(threshold/100,2)),"Configured charge threshold integral");
    for(double amplitude : {7., 8.}) {
        f=position_check::Extract(Triangle(amplitude,1,0),condition,8);
        Check(f.charge_status=="below_threshold" && f.charge==0,"8 mV boundary is zero weight");
    }
    f=position_check::Extract(Triangle(9),condition,8);
    Check(f.charge_status=="ok" && f.charge>0,"Above 8 mV has positive charge");
    // Off-sample crossings, a single above-threshold sample, and baseline offset.
    f=position_check::Extract(Triangle(75,.1),condition,20);
    Near(f.left,53-.1*(1-20./75),"Fractional left crossing");
    Near(f.charge,.1*75*(1-std::pow(20./75,2)),"One-sample pulse integral");
    f=position_check::Extract(Triangle(15),condition,20);
    Check(f.charge_status=="below_threshold" && f.charge==0,"Subthreshold must be a zero weight");
    f=position_check::Extract(Triangle(100,5),condition,20);
    Check(f.charge_status=="missing_crossing","Uncontained pulse must fail");
    auto clipped=Triangle(100); clipped.clipped=true;
    Check(position_check::Extract(clipped,condition,20).status=="clipped","Clipping must fail");
    auto nonuniform=Triangle(100); nonuniform.time_s[60]+=.01e-9;
    Check(position_check::Extract(nonuniform,condition,20).charge_status=="nonuniform_time_grid", "Nonuniform sampling must fail");
    std::cout<<"Position charge numerical checks passed\n";
}
