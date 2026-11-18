#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <memory>
#include <random>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
#include <omp.h>
#include <unistd.h>

using std::vector;
using std::array;
using std::string;
constexpr double minlen=0.000001, maxlen=8.;
inline double length_bound(double x) {return std::clamp(x,minlen,maxlen);}
inline double now() {return omp_get_wtime();}
inline double search_stop=std::numeric_limits<double>::infinity();
inline bool search_time_left() {return now()<search_stop;}
struct Alignment {
    vector<string> names;
    vector<vector<uint8_t>> seq;
    array<uint32_t,256> mask{};
    array<double,20> freq{};
    int n=0, length=0, states=0;

    Alignment()=default;
    explicit Alignment(const string& path) {
        std::ifstream f(path);
        if (!f) throw std::runtime_error("could not open alignment");
        string line;
        uint64_t nucleotide=0,letters=0,protein_only=0;
        while (std::getline(f,line)) {
            if (!line.empty() && line.back()=='\r') line.pop_back();
            if (line.empty()) continue;
            if (line[0]=='>') {
                auto first=line.find_first_not_of(" \t",1);
                if(first==string::npos) throw std::runtime_error("empty FASTA identifier");
                names.push_back(line.substr(first,line.find_last_not_of(" \t")-first+1));
                seq.emplace_back();
            } else {
                if(seq.empty()) throw std::runtime_error("missing FASTA header");
                for(unsigned char c:line) if(!std::isspace(c)) {
                    c=std::toupper(c);
                    seq.back().push_back(c);
                    if(c>='A' && c<='Z' && c!='N' && c!='X') {
                        ++letters;
                        nucleotide+=(c=='A'||c=='C'||c=='G'||c=='T'||c=='U');
                        protein_only+=std::strchr("ACGTURYSWKMBDHV",c)==nullptr;
                    }
                }
            }
        }
        n=names.size();
        if(!n || seq[0].empty()) throw std::runtime_error("empty alignment");
        length=seq[0].size();
        states=letters==0 || protein_only==0 || (nucleotide>0.95*letters && protein_only<0.001*letters) ? 4 : 20;
        string alphabet=states==4?"ACGT":"ARNDCQEGHILKMFPSTWYV";
        array<uint8_t,256> code;
        code.fill(255);
        uint32_t all=(1u<<states)-1;
        mask.fill(all);
        for(int s=0;s<states;++s) {code[alphabet[s]]=s; mask[s]=1u<<s;}
        code['-']=code['.']=254;
        int next=states;
        auto ambig=[&](char c,const char* choices){
            uint32_t bits=0;
            for(const char* p=choices;*p;++p) bits|=1u<<code[(int)*p];
            code[(int)c]=next; mask[next++]=bits;
        };
        if(states==4) {
            code['U']=code['T'];
            ambig('R',"AG");ambig('Y',"CT");ambig('S',"CG");ambig('W',"AT");
            ambig('K',"GT");ambig('M',"AC");ambig('B',"CGT");ambig('D',"AGT");
            ambig('H',"ACT");ambig('V',"ACG");
        } else {
            ambig('B',"DN");ambig('Z',"EQ");ambig('J',"IL");
        }
        for(int s=0;s<states;++s) freq[s]=0.5;
        for(auto& row:seq) {
            if((int)row.size()!=length) throw std::runtime_error("unequal aligned lengths");
            for(auto& c:row) {c=code[c]; if(c<states) freq[c]++;}
        }
        double total=std::accumulate(freq.begin(),freq.end(),0.);
        for(double& x:freq) x/=total;
    }
};

struct Edge {int u,v; double t;};
struct Node {array<int,3> edge{};int degree=0;};
struct Tree {
    int n;
    vector<Node> nodes;
    vector<Edge> edges;
    explicit Tree(int taxa):n(taxa),nodes(std::max(taxa,2*taxa-2)) {}
    int other(int e,int u) const {return edges[e].u^edges[e].v^u;}
    void link(int u,int v,double t) {
        int e=edges.size();edges.push_back({u,v,length_bound(t)});
        nodes[u].edge[nodes[u].degree++]=e;
        nodes[v].edge[nodes[v].degree++]=e;
    }
    void change_end(int e,int old_node,int new_node) {
        if(edges[e].u==old_node) edges[e].u=new_node; else edges[e].v=new_node;
    }
    void interchange(int u,int v,int a,int b) {
        for(int& e:nodes[u].edge) if(e==a){e=b;break;}
        for(int& e:nodes[v].edge) if(e==b){e=a;break;}
        change_end(a,u,v);change_end(b,v,u);
    }
    static string quote(const string& s) {
        if(s.find_first_of("()[],:;' \t\r\n")==string::npos) return s;
        string label="'";for(char c:s){label+=c;if(c=='\'')label+=c;}
        return label+"'";
    }
    void write(const string& path,const vector<string>& names) const {
        string temporary=path+".alderweft.XXXXXX";
        int fd=mkstemp(temporary.data());
        if(fd<0)throw std::runtime_error("could not create Newick output");
        close(fd);
        std::ofstream out(temporary);
        if(!out){std::remove(temporary.c_str());throw std::runtime_error("could not write Newick");}
        out<<std::setprecision(8);
        if(n==2) {
            out<<'('<<quote(names[0])<<':'<<edges[0].t/2<<','<<quote(names[1])<<':'<<edges[0].t/2<<')';
        } else {
            struct Frame {int node,parent,index,children;};
            vector<Frame> stack={{n==1?0:n,-1,0,0}};
            while(!stack.empty()){
                auto& current=stack.back();
                int u=current.node,e=current.parent;
                if(u<n)out<<quote(names[u]);
                else {
                    if(current.index==0)out<<'(';
                    while(current.index<3 && nodes[u].edge[current.index]==e)++current.index;
                    if(current.index<3){
                        int child=nodes[u].edge[current.index++];
                        if(current.children++)out<<',';
                        stack.push_back({other(child,u),child,0,0});
                        continue;
                    }
                    out<<')';
                }
                if(e>=0)out<<':'<<edges[e].t;
                stack.pop_back();
            }
        }
        out<<";\n";
        out.close();
        if(!out || std::rename(temporary.c_str(),path.c_str())!=0){
            std::remove(temporary.c_str());
            throw std::runtime_error("Newick write failed");
        }
    }
};
