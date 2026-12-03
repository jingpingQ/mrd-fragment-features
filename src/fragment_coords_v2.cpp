#include <htslib/sam.h>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <unordered_map>
#include <vector>
struct Mate { hts_pos_t start, end, expected, tlen; bool read1, rev, mate_rev; std::vector<std::pair<hts_pos_t,hts_pos_t>> blocks; };
int chrom(const char* n){
 if(!n)return 0;
 std::string name(n);
 if(name.rfind("chr",0)==0) name.erase(0,3);
 if(name.empty()||name.size()>2||name.find_first_not_of("0123456789")!=std::string::npos)return 0;
 int i=std::stoi(name);return i>=1&&i<=22?i:0;
}
int main(int argc,char** argv){
 if(argc!=5)return 2;
 auto *in=sam_open(argv[1],"rb"); if(!in)return 3;
 if(hts_set_threads(in,2)<0)return 4;
 auto *hdr=sam_hdr_read(in);if(!hdr)return 5;
 auto *rec=bam_init1();if(!rec)return 6;
 std::ofstream out(argv[2],std::ios::binary|std::ios::trunc);if(!out)return 7;
 std::ofstream mate_out(argv[3],std::ios::binary|std::ios::trunc), block_out(argv[4],std::ios::binary|std::ios::trunc);
 if(!mate_out||!block_out)return 7;
 std::unordered_map<std::string,Mate> pending;
 std::map<hts_pos_t,std::vector<std::string>> expires;
 int tid=-1,c=0,rc; hts_pos_t pos=-1;
 uint64_t seen=0,wrote=0,bad=0,missing=0,short_n=0,long_n=0;
 std::array<uint64_t,2> eligible_reads{},duplicate_reads{};
 const uint16_t reject=BAM_FUNMAP|BAM_FMUNMAP|BAM_FSECONDARY|BAM_FSUPPLEMENTARY|BAM_FQCFAIL;
 while((rc=sam_read1(in,hdr,rec))>=0){
  ++seen; const auto& b=rec->core;
  if(b.tid<0)continue;
  if(b.tid!=tid){
   if(tid>b.tid)return 8;
   missing+=pending.size();pending.clear();expires.clear();tid=b.tid;pos=-1;c=chrom(sam_hdr_tid2name(hdr,tid));
  }
  if(b.pos<pos)return 8;
  pos=b.pos;
  while(!expires.empty()&&expires.begin()->first<pos){
   const auto& e=*expires.begin();for(const auto& name:e.second){auto j=pending.find(name);if(j!=pending.end()&&j->second.expected==e.first){pending.erase(j);++missing;}}
   expires.erase(expires.begin());
  }
  bool read1=b.flag&BAM_FREAD1,read2=b.flag&BAM_FREAD2;
  hts_pos_t len=std::llabs(b.isize);
  if(!c||!(b.flag&BAM_FPAIRED)||!(b.flag&BAM_FPROPER_PAIR)||(b.flag&reject)||b.qual<30||b.mtid!=b.tid||read1==read2||len<100||len>220||b.mpos<0||std::llabs(b.mpos-b.pos)>220)continue;
  const size_t band=len<150?0:1;
  ++eligible_reads[band];
  if(b.flag&BAM_FDUP){++duplicate_reads[band];continue;}
  Mate now{b.pos,bam_endpos(rec),b.mpos,len,read1,bool(b.flag&BAM_FREVERSE),bool(b.flag&BAM_FMREVERSE)};
  hts_pos_t cp=b.pos; const uint32_t *cigar=bam_get_cigar(rec);
  for(uint32_t j=0;j<b.n_cigar;++j){
    auto op=bam_cigar_op(cigar[j]);auto len=bam_cigar_oplen(cigar[j]);
    if(op==BAM_CMATCH||op==BAM_CEQUAL||op==BAM_CDIFF){
      if(!now.blocks.empty()&&now.blocks.back().second==cp)now.blocks.back().second=cp+len;
      else now.blocks.emplace_back(cp,cp+len);
    }
    if(bam_cigar_type(op)&2)cp+=len;
  }
  if(now.blocks.empty())continue;
  std::string name(bam_get_qname(rec));
  auto i=pending.find(name);
  if(i==pending.end()){
   if(now.expected>=now.start){pending.emplace(name,now);expires[now.expected].push_back(name);}continue;
  }
  Mate a=i->second;pending.erase(i);
  if(a.expected!=now.start||now.expected!=a.start||a.read1==now.read1||a.rev!=now.mate_rev||now.rev!=a.mate_rev||a.rev==now.rev){++bad;continue;}
  const auto start=std::min(a.start,now.start),end=std::max(a.end,now.end),l=end-start;
  if(start<0||l<100||l>220||l!=a.tlen||l!=now.tlen||end>sam_hdr_tid2len(hdr,tid)){++bad;continue;}
  const Mate& r1=a.read1?a:now;
  const Mate& r2=a.read1?now:a;
  if(r1.blocks.size()>255||r2.blocks.size()>255)return 10;
  uint8_t mate[4]={uint8_t(r1.start-start),uint8_t(r2.start-start),uint8_t(r1.blocks.size()),uint8_t(r2.blocks.size())};
  mate_out.write(reinterpret_cast<const char*>(mate),sizeof mate);
  for(const auto* read:{&r1,&r2}){
    for(auto p:read->blocks){
      if(p.first<start||p.second>end||p.first>=p.second)return 11;
      uint8_t packed[2]={uint8_t(p.first-start),uint8_t(p.second-start)};
      block_out.write(reinterpret_cast<const char*>(packed),sizeof packed);
    }
  }
  uint32_t data[2]={uint32_t(start),uint32_t((c<<8)|l)};
  out.write(reinterpret_cast<const char*>(data),sizeof data);++wrote;if(l<150)++short_n;else ++long_n;
 }
 out.close();mate_out.close();block_out.close();missing+=pending.size();bam_destroy1(rec);sam_hdr_destroy(hdr);int closed=sam_close(in);
 std::cout<<"records\t"<<seen<<"\nfragments\t"<<wrote<<"\nshort\t"<<short_n<<"\nlong\t"<<long_n<<"\npair_inconsistent\t"<<bad<<"\nexpired_mates\t"<<missing<<"\n";
 std::cout<<"eligible_short_reads\t"<<eligible_reads[0]<<"\neligible_long_reads\t"<<eligible_reads[1]
          <<"\nduplicate_short_reads\t"<<duplicate_reads[0]<<"\nduplicate_long_reads\t"<<duplicate_reads[1]<<"\n";
 return (rc!=-1||closed!=0||!out||!mate_out||!block_out||wrote==0)?9:0;
}
