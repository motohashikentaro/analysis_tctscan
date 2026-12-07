// C++17 + ROOT 6. Usage: ./trc_to_root /path/scan_20261021_154341 [output.root]
// One TTree entry = one laser shot, event_number = CSV index / filename number.
#include <TFile.h>
#include <TTree.h>
#include <TNamed.h>
#include <TParameter.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <regex>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
namespace fs = std::filesystem;
using Bytes = std::vector<unsigned char>;
void require(bool ok, const std::string& msg) { if (!ok) throw std::runtime_error(msg); }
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
    require(!quoted,"Unclosed CSV quote (multiline cells unsupported)");
    out.push_back(trim(cell)); return out;
}
long long integer(const std::string& s) {
    size_t n=0; auto v=std::stoll(s,&n); require(n==s.size(),"Invalid integer: "+s); return v;
}
double real(const std::string& s) {
    size_t n=0; auto v=std::stod(s,&n); require(n==s.size() && std::isfinite(v),"Invalid number: "+s);return v;
}
struct Point { Long64_t index; double x,y,z,tune; std::string status,timestamp; };
std::vector<Point> readCsv(const fs::path& path) {
    std::ifstream f(path); require(bool(f),"Cannot open CSV: "+path.string());
    std::map<std::string,size_t> columns; std::vector<Point> rows; std::set<Long64_t> ids;
    std::string line; size_t lineno=0;
    while (std::getline(f,line)) {
        ++lineno;
        if (lineno==1 && line.compare(0,3,"\xEF\xBB\xBF")==0) line.erase(0,3);
        line=trim(line); if(line.empty()) continue;
        auto cells=csvFields(line); if(cells.empty() || cells[0].empty() || cells[0][0]=='#') continue;
        if(columns.empty()) {
            for(size_t i=0;i<cells.size();++i) require(columns.emplace(cells[i],i).second,"Duplicate CSV column");
            for(auto key:{"index","x_um","y_um","z_um"}) require(columns.count(key),std::string("Missing CSV column: ")+key);
            continue;
        }
        auto get=[&](const std::string& key)->std::string {
            auto it=columns.find(key);if(it==columns.end())return "";
            require(it->second<cells.size(),"CSV row too short at line "+std::to_string(lineno));return cells[it->second];
        };
        Point p; p.index=integer(get("index")); require(p.index>=0 && ids.insert(p.index).second,"Invalid/duplicate CSV index");
        p.x=real(get("x_um"));p.y=real(get("y_um"));p.z=real(get("z_um"));
        auto tune=get("tune_pct");p.tune=tune.empty()?std::numeric_limits<double>::quiet_NaN():real(tune);
        p.status=get("status");p.timestamp=get("timestamp");
        require(p.status.empty() || p.status=="ok","CSV status is not ok at index "+std::to_string(p.index));
        rows.push_back(p);
    }
    require(!rows.empty(),"No CSV data rows");return rows;
}
struct Reader {
    Bytes b; size_t base=0; bool little=true;
    explicit Reader(const fs::path& path) {
        std::ifstream f(path,std::ios::binary|std::ios::ate);require(bool(f),"Cannot open trace");
        auto size=f.tellg();require(size>0 && size<2147483648LL,"Only nonempty traces <2 GiB supported");
        b.resize(static_cast<size_t>(size));f.seekg(0);f.read(reinterpret_cast<char*>(b.data()),size);require(bool(f),"Trace read failed");
        const std::string tag="WAVEDESC";auto it=std::search(b.begin(),b.end(),tag.begin(),tag.end());
        require(it!=b.end(),"WAVEDESC missing");base=static_cast<size_t>(it-b.begin());
        if(b[0]=='#') {
            require(b.size()>2 && b[1]>='1' && b[1]<='9',"Unsupported IEEE block header");size_t n=b[1]-'0';
            require(b.size()>=2+n && base==2+n,"Invalid IEEE block prefix");
            std::string digits(b.begin()+2,b.begin()+2+n);
            require(std::all_of(digits.begin(),digits.end(),[](char c){return c>='0'&&c<='9';}),"Invalid block length");
            require(std::stoull(digits)==b.size()-base,"Declared block length != file length");
        } else require(base==0,"Unsupported trace prefix");
        require(b.size()-base>=346,"Truncated descriptor");
        require(str(16,16)=="LECROY_2_3","Only verified LECROY_2_3 template supported");
        if(b[base+34]==1 && b[base+35]==0) little=true;
        else if(b[base+34]==0 && b[base+35]==0) little=false;
        else throw std::runtime_error("Invalid COMM_ORDER");
    }
    uint64_t u(size_t off,size_t n) const {
        require(off<=b.size()-base && n<=b.size()-base-off,"Out-of-bounds binary field");
        uint64_t v=0;for(size_t i=0;i<n;++i)v|=uint64_t(b[base+off+i])<<(8*(little?i:n-1-i));return v;
    }
    int32_t i32(size_t o) const {auto x=u(o,4);return static_cast<int32_t>(x<=0x7fffffff?int64_t(x):int64_t(x)-0x100000000LL);}
    int i16(size_t o) const {auto x=u(o,2);return x<32768?int(x):int(x)-65536;}
    float f32(size_t o) const {uint32_t x=static_cast<uint32_t>(u(o,4));float v;std::memcpy(&v,&x,4);return v;}
    double f64(size_t o) const {uint64_t x=u(o,8);double v;std::memcpy(&v,&x,8);return v;}
    std::string str(size_t o,size_t n) const {require(o+n<=b.size()-base,"Invalid string field");std::string s;for(size_t i=0;i<n && b[base+o+i];++i)s+=char(b[base+o+i]);return s;}
};
struct Trace {
    int segments=0,samples=0,type=0,bits=0; double gain=0,voffset=0,dt=0;
    std::vector<short> raw; std::vector<double> elapsed,t0;
    std::array<unsigned char,16> stamp{};std::string instrument;
};
Trace readTrace(const fs::path& path,int ch) {
    try {
        Reader r(path);Trace t;
        auto length=[&](size_t off){int v=r.i32(off);require(v>=0,"Negative block length");return size_t(v);};
        size_t desc=length(36),user=length(40),trigbytes=length(48),wavebytes=length(60);
        require(desc>=346,"Descriptor shorter than required fields");
        for(size_t off:{44,52,56,64,68,72})require(length(off)==0,"Unsupported auxiliary/RIS/second data block");
        require(r.i32(132)==0 && r.i32(136)==1,"Partial/sparsed waveforms unsupported");
        require(r.i32(148)==1 && r.i16(318)==0,"Averaged/processed waveforms unsupported");
        int count=r.i32(116);t.segments=r.i32(144);t.type=r.i16(32);t.bits=r.i16(172);
        require(t.type==0 || t.type==1,"Unknown COMM_TYPE");
        require(t.segments>1 && count>0 && count%t.segments==0,"Invalid sequence shape");
        require(r.i32(124)==0 && r.i32(128)==count-1,"Partial/invalid sample range");
        require(r.i16(344)==ch-1,"Filename channel != WAVE_SOURCE");
        require(wavebytes==size_t(count)*(t.type?2:1),"Waveform byte count mismatch");
        require(trigbytes==size_t(t.segments)*16,"Trigger byte count mismatch");
        size_t ts=desc+user, ws=ts+trigbytes;
        require(ws<=r.b.size()-r.base && wavebytes==r.b.size()-r.base-ws,"Block lengths do not match file size");
        t.samples=count/t.segments;t.gain=r.f32(156);t.voffset=r.f32(160);t.dt=r.f32(176);
        require(std::isfinite(t.gain)&&t.gain>0&&std::isfinite(t.voffset)&&std::isfinite(t.dt)&&t.dt>0,"Invalid scaling");
        require(r.str(196,48)=="V" && r.str(244,48)=="S","Expected voltage [V] and time [s]");
        t.instrument=r.str(76,16);std::copy_n(r.b.begin()+r.base+296,16,t.stamp.begin());
        t.elapsed.resize(t.segments);t.t0.resize(t.segments);
        for(int j=0;j<t.segments;++j) {
            t.elapsed[j]=r.f64(ts+16*size_t(j));t.t0[j]=r.f64(ts+16*size_t(j)+8);
            require(std::isfinite(t.elapsed[j])&&std::isfinite(t.t0[j]),"Nonfinite trigger data");
            require(j==0?t.elapsed[j]==0:t.elapsed[j]>t.elapsed[j-1],"Invalid trigger sequence");
        }
        require(t.t0[0]==r.f64(180),"First trigger offset inconsistent with descriptor");
        t.raw.resize(count);
        for(int k=0;k<count;++k) {
            int x;if(t.type)x=r.i16(ws+2*size_t(k));else {auto v=r.u(ws+size_t(k),1);x=v<128?int(v):int(v)-256;}
            t.raw[k]=static_cast<short>(x);
        }
        return t;
    } catch(const std::exception& e) {throw std::runtime_error(path.string()+": "+e.what());}
}
using TraceFiles=std::map<Long64_t,std::array<fs::path,4>>;
TraceFiles traceFiles(const fs::path& dir) {
    TraceFiles files;std::regex re(R"(^C([1-4])--.+--([0-9]+)\.trc$)",std::regex::icase);
    for(const auto& e:fs::directory_iterator(dir)) {
        if(!e.is_regular_file())continue;
        std::smatch m;auto name=e.path().filename().string();
        if(!std::regex_match(name,m,re))continue;
        int ch=std::stoi(m[1])-1;auto id=integer(m[2]);
        require(files[id][ch].empty(),"Duplicate trace channel/index: "+name);files[id][ch]=e.path();
    }
    return files;
}
int main(int argc,char** argv) {
    fs::path partial;bool created=false;
    try {
        if(argc<2 || argc>3 || std::string(argv[1])=="--help") {
            std::cout<<"Usage: "<<argv[0]<<" /path/scan_YYYYMMDD_HHMMSS [output.root]\n";
            return argc==2?0:1;
        }
        static_assert(sizeof(short)==2 && sizeof(float)==4 && sizeof(double)==8,"Unsupported platform");
        static_assert(std::numeric_limits<float>::is_iec559 && std::numeric_limits<double>::is_iec559,"IEEE floats required");

        // file reading =======================================================================================================================================================
        fs::path base=fs::absolute(argv[1]).lexically_normal();
        fs::path csv=base.string()+".csv";require(fs::is_regular_file(csv),"CSV not found: "+csv.string());
        auto points=readCsv(csv);std::string prefix=base.filename().string()+"_";
        std::vector<fs::path> candidates;
        for(const auto& e:fs::directory_iterator(base.parent_path())) {
            if(e.is_directory() && e.path().filename().string().rfind(prefix,0)==0 && !traceFiles(e.path()).empty())candidates.push_back(e.path());
        }
        require(candidates.size()==1,"Expected exactly one trace directory beginning with "+prefix+"; found "+std::to_string(candidates.size()));
        auto dir=candidates[0];auto files=traceFiles(dir);
        require(files.size()==points.size(),"CSV/trace index count mismatch (extra or missing indices)");
        for(const auto& p:points) {
            require(files.count(p.index),"No traces for CSV index "+std::to_string(p.index));
            for(int ch=0;ch<4;++ch)require(!files.at(p.index)[ch].empty(),"Missing C"+std::to_string(ch+1)+" at index "+std::to_string(p.index));
        }
        fs::path output=argc==3?fs::absolute(argv[2]):fs::path(base.string()+".root");
        require(!fs::exists(output),"Output already exists (will not overwrite): "+output.string());
        partial=output.string()+".partial";require(!fs::exists(partial),"Partial output already exists: "+partial.string());
        std::cout<<"CSV: "<<csv<<"\nTraces: "<<dir<<"\nOutput: "<<output<<"\n";
        {
            TFile f(partial.c_str(),"CREATE");require(!f.IsZombie(),"Cannot create ROOT output");created=true;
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
                for(int ch=0;ch<4;++ch)traces[ch]=readTrace(files.at(p.index)[ch],ch+1);
                event_number=p.index;x=p.x;y=p.y;z=p.z;tune=p.tune;status=p.status;stage_timestamp=p.timestamp;
                nsegments=traces[0].segments;
                std::copy(traces[0].stamp.begin(),traces[0].stamp.end(),scope_timestamp_bytes);
                for(int ch=0;ch<4;++ch) {
                    auto& t=traces[ch];require(t.segments==nsegments,"Cross-channel segment count mismatch");
                    require(t.stamp==traces[0].stamp,"Cross-channel acquisition timestamp mismatch");
                    nsamples[ch]=t.samples;dt[ch]=t.dt;gain[ch]=t.gain;offset[ch]=t.voffset;comm_type[ch]=t.type;nominal_bits[ch]=t.bits;
                    raw[ch].resize(t.samples);voltage[ch].resize(t.samples);
                    filename[ch]=files.at(p.index)[ch].filename().string();instrument[ch]=t.instrument;
                }
                require(info.Fill()>0,"Failed to fill scan_info");
                for(segment_number=0;segment_number<nsegments;++segment_number) {
                    for(int ch=0;ch<4;++ch) {
                        auto& t=traces[ch];t0[ch]=t.t0[segment_number];elapsed[ch]=t.elapsed[segment_number];
                        require(std::abs(elapsed[ch]-traces[0].elapsed[segment_number])<=1e-12,"Cross-channel trigger time mismatch");
                        clipped[ch]=false;int lo=t.type?-32768:-128,hi=t.type?32767:127;
                        for(int i=0;i<t.samples;++i) {
                            short a=t.raw[size_t(segment_number)*t.samples+i];raw[ch][i]=a;
                            voltage[ch][i]=static_cast<float>(double(a)*gain[ch]-offset[ch]);
                            if(a==lo || a==hi)clipped[ch]=true;
                        }
                        if(clipped[ch])++clipped_waveforms;
                    }
                    require(tree.Fill()>0,"Failed to fill waveforms");++entries;
                }
                ++npoint;if(npoint%10==0 || npoint==points.size())std::cout<<npoint<<"/"<<points.size()<<" points, "<<entries<<" entries\n";
            }
            require(tree.GetEntries()==entries && info.GetEntries()==static_cast<Long64_t>(points.size()),"Entry count mismatch");
            TNamed convention("conventions","event_number=CSV index=filename number; segment_number is zero-based; channel arrays C1..C4; t[s]=t0_s[ch]+i*dt_s[ch]; V=raw*gain-vertical_offset; voltage vectors are float V; no interpolation or baseline subtraction");
            TNamed csvSource("source_csv",csv.c_str()),trcSource("source_trace_directory",dir.c_str());
            TParameter<Long64_t> expected("expected_entries",entries);
            TParameter<Long64_t> clipcount("clipped_channel_waveforms",clipped_waveforms);
            require(convention.Write()>0&&csvSource.Write()>0&&trcSource.Write()>0&&expected.Write()>0&&clipcount.Write()>0,"Metadata write failed");
            require(tree.Write()>0 && info.Write()>0,"Tree write failed");
            f.Flush();require(!f.TestBit(TFile::kWriteError),"ROOT output write error");
            // Trees are destroyed before their owning TFile (declaration order).
            std::cout<<"Clipped channel-waveforms: "<<clipped_waveforms<<"\n";
        }
        // Reopen before making the completed output visible.
        {
            TFile check(partial.c_str(),"READ");require(!check.IsZombie(),"Cannot reopen output");
            auto* t=check.Get<TTree>("waveforms");auto* s=check.Get<TTree>("scan_info");auto* n=check.Get<TParameter<Long64_t>>("expected_entries");
            require(t&&s&&n&&t->GetEntries()==n->GetVal()&&s->GetEntries()==static_cast<Long64_t>(points.size()),"Output verification failed");
            require(t->GetEntry(0)>0&&t->GetEntry(t->GetEntries()-1)>0,"Cannot read output entries");
        }
        require(!fs::exists(output),"Output appeared during conversion; refusing overwrite");
        fs::rename(partial,output);created=false;std::cout<<"Saved: "<<output<<"\n";return 0;
    } catch(const std::exception& e) {
        if(created){std::error_code ec;fs::remove(partial,ec);}
        std::cerr<<"ERROR: "<<e.what()<<"\n";return 1;
    }
}
