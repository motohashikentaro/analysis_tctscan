#ifndef TCTSCAN_WAVEFORM_IO_H
#define TCTSCAN_WAVEFORM_IO_H
#include "average_math.h"
#include <TTree.h>
#include <TBranch.h>
#include <array>
#include <charconv>
#include <climits>
#include <filesystem>
#include <map>
#include <set>
#include <sstream>
#include <string_view>

namespace tctscan::io {
namespace fs=std::filesystem;
using tctscan::require;
using tctscan::Shot;
using tctscan::Average;
using tctscan::Alignment;
inline Long64_t nonnegative(std::string_view text) {
    Long64_t number=0;
    auto result=std::from_chars(text.data(),text.data()+text.size(),number);
    require(!text.empty()&&result.ec==std::errc{}&&result.ptr==text.data()+text.size()&&number>=0,"Invalid nonnegative integer: "+std::string(text));
    return number;
}
inline std::vector<Long64_t> parseNumbers(const std::string& text,Long64_t limit) {
    require(!text.empty(),"Empty number selection");
    std::vector<Long64_t> result;std::set<Long64_t> seen;size_t start=0;
    while(start<text.size()) {
        auto stop=text.find(',',start);auto token=text.substr(start,stop==std::string::npos?stop:stop-start);
        auto colon=token.find(':');
        auto first=nonnegative(token.substr(0,colon));
        auto last=colon==std::string::npos?first:nonnegative(token.substr(colon+1));
        require(first<=last&&last<=limit,"Selection range is invalid or too large: "+token);
        require(last-first<=1000000&&result.size()+size_t(last-first)+1<=1000000,"Number selection exceeds one million entries");
        for(auto value=first;;++value) {
            require(seen.insert(value).second,"Duplicate number in selection: "+std::to_string(value));
            result.push_back(value);if(value==last)break;
        }
        if(stop==std::string::npos)break;
        start=stop+1;require(start<text.size(),"Trailing comma in selection");
    }
    return result;
}
inline std::string modeName(Alignment mode) {return mode==Alignment::Trigger?"trigger":"sample-index";}
template<class T> void bindBranch(TTree& tree,const char* name,T* address) {
    require(tree.GetBranch(name)!=nullptr,std::string("Missing branch: ")+name);
    tree.SetBranchStatus(name,1);
    require(tree.SetBranchAddress(name,address)==0,std::string("Unexpected branch type: ")+name);
}
struct ResetBranches {
    TTree& tree;
    ~ResetBranches(){tree.ResetBranchAddresses();tree.SetBranchStatus("*",1);}
};
struct Point {Long64_t id;double x,y,z;int total;};
inline std::vector<Point> readPoints(TTree& tree) {
    Long64_t id=0;Double_t x=0,y=0,z=0;Int_t total=0;
    ResetBranches guard{tree};tree.SetBranchStatus("*",0);
    bindBranch(tree,"event_number",&id);bindBranch(tree,"x_um",&x);bindBranch(tree,"y_um",&y);bindBranch(tree,"z_um",&z);bindBranch(tree,"nsegments",&total);
    std::set<Long64_t> ids;std::vector<Point> out;
    for(Long64_t entry=0;entry<tree.GetEntries();++entry) {
        require(tree.GetEntry(entry)>0,"Failed reading scan_info");
        require(id>=0&&ids.insert(id).second,"Invalid or duplicate scan_info event_number");
        require(total>0&&std::isfinite(x)&&std::isfinite(y)&&std::isfinite(z),"Invalid scan metadata");
        out.push_back({id,x,y,z,total});
    }
    require(!out.empty(),"scan_info contains no measurement points");return out;
}
struct Selection {Point point;std::vector<int> segments;std::vector<Long64_t> entries;};
template<class Options>
std::vector<Selection> choose(const std::vector<Point>& points,const Options& options) {
    const auto& ids=options.events;
    std::vector<Selection> selected;
    for(auto id:ids) {
        auto it=std::find_if(points.begin(),points.end(),[&](const Point& p){return p.id==id;});
        require(it!=points.end(),"Unknown event_number: "+std::to_string(id));
        Selection s{*it,options.segments,{}};
        if(s.segments.empty()) {
            require(options.start<it->total,"Segment start is outside event "+std::to_string(id));
            int n=options.count?options.count:it->total-options.start;
            require(n<=it->total-options.start,"Not enough shots at event "+std::to_string(id));
            for(int j=0;j<n;++j)s.segments.push_back(options.start+j);
        }
        require(s.segments.back()<it->total,"Requested segment does not exist at event "+std::to_string(id));
        selected.push_back(std::move(s));
    }
    return selected;
}
inline void indexEntries(TTree& tree,std::vector<Selection>& selected) {
    std::map<Long64_t,std::vector<Long64_t>> entries;
    for(const auto& s:selected) {
        require(s.point.total<=tree.GetEntries(),"nsegments exceeds total waveform entries");
        entries[s.point.id]=std::vector<Long64_t>(s.point.total,-1);
    }
    Long64_t event=0;Int_t segment=0;ResetBranches guard{tree};tree.SetBranchStatus("*",0);
    bindBranch(tree,"event_number",&event);bindBranch(tree,"segment_number",&segment);
    for(Long64_t entry=0;entry<tree.GetEntries();++entry) {
        require(tree.GetEntry(entry)>0,"Failed indexing waveforms");auto it=entries.find(event);if(it==entries.end())continue;
        require(segment>=0&&size_t(segment)<it->second.size(),"Invalid segment_number at event "+std::to_string(event));
        require(it->second[segment]==-1,"Duplicate segment_number at event "+std::to_string(event));it->second[segment]=entry;
    }
    for(auto& s:selected) {
        const auto& index=entries.at(s.point.id);
        require(std::none_of(index.begin(),index.end(),[](auto e){return e<0;}),"Missing waveform at event "+std::to_string(s.point.id));
        for(int segment:s.segments)s.entries.push_back(index[segment]);
    }
}
inline std::array<Average,4> readAndAverage(TTree& tree,const Selection& selected,Alignment mode) {
    Long64_t event=0;Int_t segment=0,ns[4]{};Double_t dt[4]{},t0[4]{},x=0,y=0,z=0;Bool_t clip[4]{};
    std::array<std::vector<float>,4> values;std::array<std::vector<float>*,4> pointers;
    for(int ch=0;ch<4;++ch)pointers[ch]=&values[ch];
    ResetBranches guard{tree};tree.SetBranchStatus("*",0);
    bindBranch(tree,"event_number",&event);bindBranch(tree,"segment_number",&segment);bindBranch(tree,"nsamples",ns);
    bindBranch(tree,"dt_s",dt);bindBranch(tree,"t0_s",t0);bindBranch(tree,"clipped",clip);
    bindBranch(tree,"x_um",&x);bindBranch(tree,"y_um",&y);bindBranch(tree,"z_um",&z);
    for(int ch=0;ch<4;++ch) {
        auto name="voltage_c"+std::to_string(ch+1);bindBranch(tree,name.c_str(),&pointers[ch]);tree.GetBranch(name.c_str())->SetAutoDelete(false);
    }
    std::array<std::vector<Shot>,4> shots;
    for(auto& list:shots)list.reserve(selected.entries.size());
    for(size_t i=0;i<selected.entries.size();++i) {
        require(tree.GetEntry(selected.entries[i])>0,"Failed reading selected shot");
        require(event==selected.point.id&&segment==selected.segments[i],"Indexed waveform identity changed");
        require(x==selected.point.x&&y==selected.point.y&&z==selected.point.z,"Coordinates differ between waveforms and scan_info");
        for(int ch=0;ch<4;++ch) {
            require(pointers[ch]==&values[ch]&&ns[ch]>=2&&size_t(ns[ch])==values[ch].size(),"Waveform vector length mismatch");
            shots[ch].push_back({t0[ch],dt[ch],values[ch],bool(clip[ch])});
        }
    }
    std::array<Average,4> out;
    for(int ch=0;ch<4;++ch) {
        try {out[ch]=tctscan::averageWaveforms(shots[ch],mode);}
        catch(const std::exception& e){throw std::runtime_error("event "+std::to_string(selected.point.id)+", C"+std::to_string(ch+1)+": "+e.what());}
    }
    return out;
}
template<class T> std::string selectionText(const std::vector<T>& values) {
    std::ostringstream out;
    for(size_t a=0;a<values.size();) {
        size_t b=a;while(b+1<values.size()&&values[b+1]-values[b]==1)++b;
        if(a)out<<',';
        out<<values[a];
        if(b>a)out<<':'<<values[b];
        a=b+1;
    }
    return out.str();
}
inline std::string csvQuote(const std::string& text) {
    std::string out="\"";for(char c:text){out+=c;if(c=='\"')out+='\"';}return out+'\"';
}

} // namespace tctscan::io
#endif
