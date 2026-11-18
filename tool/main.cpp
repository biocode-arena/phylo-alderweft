#include "driver.hpp"
int main(int argc,char** argv) {
    try {
        if(argc!=4)throw std::runtime_error("usage: run.sh <msa.fasta> <out.nwk> <threads>");
        omp_set_dynamic(0);omp_set_max_active_levels(1);omp_set_num_threads(std::max(1,std::atoi(argv[3])));
        double start=now();
        Alignment a(argv[1]);Taxa taxa(a);
        Tree tree=starting_tree(a);
        if(a.n==2)tree.edges[0].t=a.states==4?two_taxon_distance<4>(a):two_taxon_distance<20>(a);
        auto write=[&](const Tree& t){taxa.write(t,argv[2]);};
        write(tree);
        std::cerr<<"AlderWeft: "<<taxa.names.size()<<" taxa ("<<a.n<<" distinct), "<<a.length<<" sites, "
                 <<a.states<<" states; start "<<now()-start<<" s\n";
        Budget budget{start,taxa.names.size()>3500?40100.:6500.};
        if(a.n>=3){
            if(a.states==4)infer<4>(a,tree,write,budget);
            else infer<20>(a,tree,write,budget);
        }
        std::cerr<<"finished in "<<now()-start<<" s\n";
    } catch(const std::exception& e){std::cerr<<"AlderWeft: "<<e.what()<<'\n';return 1;}
    return 0;
}
