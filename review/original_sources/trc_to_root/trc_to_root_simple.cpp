// C++17 + ROOT 6. Usage: ./trc_to_root_simple /path/scan_20261021_154341 [output.root]
// Simplified version: assumes valid input files and arguments; explicit error checks are omitted.
// One TTree entry = one laser shot, event_number = CSV index / filename number.
#include <TFile.h>
#include <TTree.h>
#include <TNamed.h>
#include <TParameter.h>
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <regex>
#include <string>
#include <vector>
namespace fs = std::filesystem;
using Bytes = std::vector<unsigned char>;
std::string trim(std::string s) {
    auto a=s.find_first_not_of(" \t\r\n");
    return a==std::string::npos ? "" : s.substr(a,s.find_last_not_of(" \t\r\n")-a+1);
}
// RFC4180-style quoting within one line; multiline cells are not needed by stage logs.
std::vector<std::string> csvFields(const std::string& line) {
    std::vector<std::string> out; std::string cell; bool quoted=false;
    for (size_t i=0;i<line.size();++i) {
        char c=line[i];
        if (c=='"') {
            if (quoted && i+1<line.size() && line[i+1]=='"') {cell+='"';++i;}
            else quoted=!quoted;
        } else if (c==',' && !quoted) {out.push_back(trim(cell));cell.clear();}
        else cell+=c;
    }
    out.push_back(trim(cell)); return out;
}
long long integer(const std::string& s) {
    return std::stoll(s);
}
double real(const std::string& s) {
    return std::stod(s);
}
struct Point { Long64_t index; double x,y,z,tune; std::string status,timestamp; };
std::vector<Point> readCsv(const fs::path& path) {
    std::ifstream f(path);
    std::map<std::string,size_t> columns; std::vector<Point> rows;
    std::string line; size_t lineno=0;
    while (std::getline(f,line)) {
        ++lineno;
        if (lineno==1 && line.compare(0,3,"\xEF\xBB\xBF")==0) line.erase(0,3);
        line=trim(line); if(line.empty()) continue;
        auto cells=csvFields(line); if(cells.empty() || cells[0].empty() || cells[0][0]=='#') continue;
        if(columns.empty()) {
            for(size_t i=0;i<cells.size();++i) columns.emplace(cells[i],i);
            continue;
        }
        auto get=[&](const std::string& key)->std::string {
            auto it=columns.find(key);if(it==columns.end())return "";
            return cells[it->second];
        };
        Point p; p.index=integer(get("index"));
        p.x=real(get("x_um"));p.y=real(get("y_um"));p.z=real(get("z_um"));
        auto tune=get("tune_pct");p.tune=tune.empty()?std::numeric_limits<double>::quiet_NaN():real(tune);
        p.status=get("status");p.timestamp=get("timestamp");
        rows.push_back(p);
    }
    return rows;
}
struct Reader {
    Bytes b; size_t base=0; bool little=true;
    explicit Reader(const fs::path& path) {
        std::ifstream f(path,std::ios::binary|std::ios::ate);
        auto size=f.tellg();
        b.resize(static_cast<size_t>(size));f.seekg(0);f.read(reinterpret_cast<char*>(b.data()),size);
        const std::string tag="WAVEDESC";auto it=std::search(b.begin(),b.end(),tag.begin(),tag.end());
        base=static_cast<size_t>(it-b.begin());
        if(b[base+34]==1 && b[base+35]==0) little=true;
        else if(b[base+34]==0 && b[base+35]==0) little=false;
    }
    uint64_t u(size_t off,size_t n) const {
        uint64_t v=0;for(size_t i=0;i<n;++i)v|=uint64_t(b[base+off+i])<<(8*(little?i:n-1-i));return v;
    }
    int32_t i32(size_t o) const {auto x=u(o,4);return static_cast<int32_t>(x<=0x7fffffff?int64_t(x):int64_t(x)-0x100000000LL);}
    int i16(size_t o) const {auto x=u(o,2);return x<32768?int(x):int(x)-65536;}
    float f32(size_t o) const {uint32_t x=static_cast<uint32_t>(u(o,4));float v;std::memcpy(&v,&x,4);return v;}
    double f64(size_t o) const {uint64_t x=u(o,8);double v;std::memcpy(&v,&x,8);return v;}
    std::string str(size_t o,size_t n) const {std::string s;for(size_t i=0;i<n && b[base+o+i];++i)s+=char(b[base+o+i]);return s;}
};
struct Trace {
    int segments=0,samples=0,type=0,bits=0; double gain=0,voffset=0,dt=0;
    std::vector<short> raw; std::vector<double> elapsed,t0;
    std::array<unsigned char,16> stamp{};std::string instrument;
};
Trace readTrace(const fs::path& path) {
    Reader r(path);Trace t;
    auto length=[&](size_t off){int v=r.i32(off);return size_t(v);};
    size_t desc=length(36),user=length(40),trigbytes=length(48);
    int count=r.i32(116);t.segments=r.i32(144);t.type=r.i16(32);t.bits=r.i16(172);
    size_t ts=desc+user, ws=ts+trigbytes;
    t.samples=count/t.segments;t.gain=r.f32(156);t.voffset=r.f32(160);t.dt=r.f32(176);
    t.instrument=r.str(76,16);std::copy_n(r.b.begin()+r.base+296,16,t.stamp.begin());
    t.elapsed.resize(t.segments);t.t0.resize(t.segments);
    for(int j=0;j<t.segments;++j) {
        t.elapsed[j]=r.f64(ts+16*size_t(j));t.t0[j]=r.f64(ts+16*size_t(j)+8);
    }
    t.raw.resize(count);
    for(int k=0;k<count;++k) {
        int x;if(t.type)x=r.i16(ws+2*size_t(k));else {auto v=r.u(ws+size_t(k),1);x=v<128?int(v):int(v)-256;}
        t.raw[k]=static_cast<short>(x);
    }
    return t;
}
using TraceFiles=std::map<Long64_t,std::array<fs::path,4>>;
TraceFiles traceFiles(const fs::path& dir) {
    TraceFiles files;std::regex re(R"(^C([1-4])--.+--([0-9]+)\.trc$)",std::regex::icase);
    for(const auto& e:fs::directory_iterator(dir)) {
        if(!e.is_regular_file())continue;
        std::smatch m;auto name=e.path().filename().string();
        if(!std::regex_match(name,m,re))continue;
        int ch=std::stoi(m[1])-1;auto id=integer(m[2]);
        files[id][ch]=e.path();
    }
    return files;
}
int main(int argc,char** argv) {
    fs::path partial;
    if(argc<2 || argc>3 || std::string(argv[1])=="--help") {
        std::cout<<"Usage: "<<argv[0]<<" /path/scan_YYYYMMDD_HHMMSS [output.root]\n";
        return argc==2?0:1;
    }
    // Locate the CSV and trace files.
    fs::path base=fs::absolute(argv[1]).lexically_normal();
    fs::path csv=base.string()+".csv";
    auto points=readCsv(csv);std::string prefix=base.filename().string()+"_";
    std::vector<fs::path> candidates;
    for(const auto& e:fs::directory_iterator(base.parent_path())) {
        if(e.is_directory() && e.path().filename().string().rfind(prefix,0)==0 && !traceFiles(e.path()).empty())candidates.push_back(e.path());
    }
    auto dir=candidates[0];auto files=traceFiles(dir);
    fs::path output=argc==3?fs::absolute(argv[2]):fs::path(base.string()+".root");
    partial=output.string()+".partial";
    std::cout<<"CSV: "<<csv<<"\nTraces: "<<dir<<"\nOutput: "<<output<<"\n";
    {
        TFile f(partial.c_str(),"CREATE");
        f.SetCompressionLevel(4);
        TTree tree("waveforms","One entry per laser shot; event_number is CSV index");
        TTree info("scan_info","One entry per CSV index; channel metadata order C1,C2,C3,C4");
        Long64_t event_number=0;Int_t segment_number=0,nsegments=0,nsamples[4]{},comm_type[4]{},nominal_bits[4]{};
        Double_t x=0,y=0,z=0,tune=0,dt[4]{},t0[4]{},elapsed[4]{},gain[4]{},offset[4]{};
        Bool_t clipped[4]{}; std::array<std::vector<short>,4> raw;
        std::array<std::vector<float>,4> voltage;
        std::array<std::string,4> filename,instrument;
        std::string stage_timestamp,status;
        UChar_t scope_timestamp_bytes[16]{};
        tree.Branch("event_number",&event_number,"event_number/L");
        tree.Branch("segment_number",&segment_number,"segment_number/I");
        tree.Branch("x_um",&x,"x_um/D");tree.Branch("y_um",&y,"y_um/D");tree.Branch("z_um",&z,"z_um/D");
        tree.Branch("nsamples",nsamples,"nsamples[4]/I");
        tree.Branch("dt_s",dt,"dt_s[4]/D");tree.Branch("t0_s",t0,"t0_s[4]/D");
        tree.Branch("trigger_elapsed_s",elapsed,"trigger_elapsed_s[4]/D");
        tree.Branch("clipped",clipped,"clipped[4]/O");
        info.Branch("event_number",&event_number,"event_number/L");
        info.Branch("nsegments",&nsegments,"nsegments/I");info.Branch("nsamples",nsamples,"nsamples[4]/I");
        info.Branch("x_um",&x,"x_um/D");info.Branch("y_um",&y,"y_um/D");info.Branch("z_um",&z,"z_um/D");
        info.Branch("tune_pct",&tune,"tune_pct/D");info.Branch("status",&status);info.Branch("stage_timestamp",&stage_timestamp);
        info.Branch("scope_timestamp_bytes",scope_timestamp_bytes,"scope_timestamp_bytes[16]/b");
        info.Branch("gain_V_per_count",gain,"gain_V_per_count[4]/D");info.Branch("vertical_offset_V",offset,"vertical_offset_V[4]/D");
        info.Branch("dt_s",dt,"dt_s[4]/D");info.Branch("comm_type",comm_type,"comm_type[4]/I");info.Branch("nominal_bits",nominal_bits,"nominal_bits[4]/I");
        for(int ch=0;ch<4;++ch) {
            auto suffix=std::to_string(ch+1);
            tree.Branch(("raw_c"+suffix).c_str(),&raw[ch]);tree.Branch(("voltage_c"+suffix).c_str(),&voltage[ch]);
            info.Branch(("file_c"+suffix).c_str(),&filename[ch]);info.Branch(("instrument_c"+suffix).c_str(),&instrument[ch]);
        }
        Long64_t entries=0,clipped_waveforms=0;size_t npoint=0;
        tree.SetAutoFlush(-32*1024*1024);
        for(const auto& p:points) {
            std::array<Trace,4> traces;
            for(int ch=0;ch<4;++ch)traces[ch]=readTrace(files.at(p.index)[ch]);
            event_number=p.index;x=p.x;y=p.y;z=p.z;tune=p.tune;status=p.status;stage_timestamp=p.timestamp;
            nsegments=traces[0].segments;
            std::copy(traces[0].stamp.begin(),traces[0].stamp.end(),scope_timestamp_bytes);
            for(int ch=0;ch<4;++ch) {
                auto& t=traces[ch];
                nsamples[ch]=t.samples;dt[ch]=t.dt;gain[ch]=t.gain;offset[ch]=t.voffset;comm_type[ch]=t.type;nominal_bits[ch]=t.bits;
                raw[ch].resize(t.samples);voltage[ch].resize(t.samples);
                filename[ch]=files.at(p.index)[ch].filename().string();instrument[ch]=t.instrument;
            }
            info.Fill();
            for(segment_number=0;segment_number<nsegments;++segment_number) {
                for(int ch=0;ch<4;++ch) {
                    auto& t=traces[ch];t0[ch]=t.t0[segment_number];elapsed[ch]=t.elapsed[segment_number];
                    clipped[ch]=false;int lo=t.type?-32768:-128,hi=t.type?32767:127;
                    for(int i=0;i<t.samples;++i) {
                        short a=t.raw[size_t(segment_number)*t.samples+i];raw[ch][i]=a;
                        voltage[ch][i]=static_cast<float>(double(a)*gain[ch]-offset[ch]);
                        if(a==lo || a==hi)clipped[ch]=true;
                    }
                    if(clipped[ch])++clipped_waveforms;
                }
                tree.Fill();++entries;
            }
            ++npoint;if(npoint%10==0 || npoint==points.size())std::cout<<npoint<<"/"<<points.size()<<" points, "<<entries<<" entries\n";
        }
        TNamed convention("conventions","event_number=CSV index=filename number; segment_number is zero-based; channel arrays C1..C4; t[s]=t0_s[ch]+i*dt_s[ch]; V=raw*gain-vertical_offset; voltage vectors are float V; no interpolation or baseline subtraction");
        TNamed csvSource("source_csv",csv.c_str()),trcSource("source_trace_directory",dir.c_str());
        TParameter<Long64_t> expected("expected_entries",entries);
        TParameter<Long64_t> clipcount("clipped_channel_waveforms",clipped_waveforms);
        convention.Write();csvSource.Write();trcSource.Write();expected.Write();clipcount.Write();
        tree.Write();info.Write();
        f.Flush();
        // Trees are destroyed before their owning TFile (declaration order).
        std::cout<<"Clipped channel-waveforms: "<<clipped_waveforms<<"\n";
    }
    fs::rename(partial,output);std::cout<<"Saved: "<<output<<"\n";return 0;
}
