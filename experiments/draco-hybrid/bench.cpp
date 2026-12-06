// Google Draco 1.5.9, point clouds with one generic, unquantized uint8 tag.
// Input and decoded output are little-endian float32 XYZ + uint8 tag.
#include "draco/point_cloud/point_cloud_builder.h"
#include "draco/compression/encode.h"
#include "draco/compression/decode.h"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstring>
#include <fstream>
#include <iostream>
#include <iterator>
#include <stdexcept>
using namespace draco;
using Clock = std::chrono::steady_clock;
double restore(const char *data,size_t size,bool mm,unsigned expected,const char *dst) {
  Decoder dec; DecoderBuffer buffer;buffer.Init(data,size);
  auto decode_start=Clock::now();
  auto decoded=dec.DecodePointCloudFromBuffer(&buffer);
  if(!decoded.ok()) throw std::runtime_error(decoded.status().error_msg_string());
  auto end=Clock::now();
  auto &pc=*decoded.value();
  auto *xyz=pc.GetNamedAttribute(GeometryAttribute::POSITION);
  auto *tags=pc.GetNamedAttribute(GeometryAttribute::GENERIC);
  if(!xyz || (tags && tags->data_type()!=DT_UINT8) || (expected && pc.num_points()!=expected)) throw std::runtime_error("attribute or point count mismatch");
  std::vector<char> bytes(pc.num_points()*13);
  for(unsigned i=0;i<pc.num_points();++i) {
    float p[3];const auto v=xyz->mapped_index(PointIndex(i));
    if(mm) {
      int32_t grid[3]; xyz->GetValue(v,grid);
      for(int k=0;k<3;++k)p[k]=float(double(grid[k])/1000);
    } else xyz->GetValue(v,p);
    std::memcpy(bytes.data()+13*i,p,12);
    if(tags) tags->GetValue(tags->mapped_index(PointIndex(i)),bytes.data()+13*i+12);
    else bytes[13*i+12]=0;
  }
  std::ofstream(dst,std::ios::binary).write(bytes.data(),bytes.size());
  return std::chrono::duration<double,std::milli>(end-decode_start).count();
}
int main(int argc, char **argv) try {
  if(argc==5 && std::string(argv[1])=="decode") {
    std::ifstream in(argv[3],std::ios::binary);
    std::vector<char> bytes((std::istreambuf_iterator<char>(in)),{});
    std::cout << restore(bytes.data(),bytes.size(),std::string(argv[2])=="mm",0,argv[4]) << "\n";
    return 0;
  }
  if(argc!=7) throw std::runtime_error("MODE(float|mm) BITS SPEED INPUT OUTPUT.drc DECODED");
  bool just_pos=std::string(argv[1])=="pos"; bool mm=just_pos || std::string(argv[1])=="mm"; int bits=std::stoi(argv[2]),speed=std::stoi(argv[3]);
  std::ifstream in(argv[4],std::ios::binary);
  std::vector<char> raw((std::istreambuf_iterator<char>(in)),{});
  if(raw.empty() || raw.size()%13) throw std::runtime_error("invalid input size");
  auto start=Clock::now();
  PointCloudBuilder b;
  b.Start(raw.size()/13);
  int pos=b.AddAttribute(GeometryAttribute::POSITION,3,mm?DT_INT32:DT_FLOAT32);
  int tag=just_pos?-1:b.AddAttribute(GeometryAttribute::GENERIC,1,DT_UINT8);
  for(unsigned i=0;i<raw.size()/13;++i) {
    float p[3]; std::memcpy(p,raw.data()+13*i,12);
    if(mm) {
      int32_t grid[3];
      for(int k=0;k<3;++k) {
        grid[k]=std::lround(double(p[k])*1000);
        if(float(double(grid[k])/1000)!=p[k]) throw std::runtime_error("not exact millimetres");
      }
      b.SetAttributeValueForPoint(pos,PointIndex(i),grid);
    } else b.SetAttributeValueForPoint(pos,PointIndex(i),p);
    if(!just_pos) b.SetAttributeValueForPoint(tag,PointIndex(i),raw.data()+13*i+12);
  }
  auto cloud=b.Finalize(false);
  Encoder enc;
  enc.SetSpeedOptions(speed,speed);
  if(!mm && bits) enc.SetAttributeQuantization(GeometryAttribute::POSITION,bits);
  EncoderBuffer out;
  auto built=Clock::now();
  auto status=enc.EncodePointCloudToBuffer(*cloud,&out);
  if(!status.ok()) throw std::runtime_error(status.error_msg_string());
  auto encoded=Clock::now();
  std::ofstream(argv[5],std::ios::binary).write(out.data(),out.size());
  double dec_ms=0;
  if(std::string(argv[6])!="-") dec_ms=restore(out.data(),out.size(),mm,cloud->num_points(),argv[6]);
  auto ms=[](auto a,auto b){return std::chrono::duration<double,std::milli>(b-a).count();};
  std::cout << ms(start,built)<<" "<<ms(built,encoded)<<" "<<dec_ms<<"\n";
} catch(const std::exception &e) {std::cerr<<e.what()<<"\n";return 1;}
