#pragma once
#include "pnet80_checkpoint.h"
#include <filesystem>
#include <random>
#include <system_error>
#include <fstream>
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#else
#include <cstdlib>
#include <cstdio>
#include <cerrno>
#endif
namespace pnet104 {
namespace fs=std::filesystem;
using pnet79::ck;
struct TemporaryDirectory {
 fs::path path;
 explicit TemporaryDirectory(const fs::path& parent){
#ifdef _WIN32
  std::random_device random;for(int i=0;i<64;++i){auto p=parent/(L".pnet-"+std::to_wstring(random())+L"-"+std::to_wstring(random()));std::error_code ec;if(fs::create_directory(p,ec)){path=std::move(p);return;}if(ec&&ec!=std::errc::file_exists)throw std::system_error(ec,"checkpoint temporary directory");}throw std::runtime_error("checkpoint temporary directory collision");
#else
  auto name=(parent/".pnet-XXXXXX").string();std::vector<char> buf(name.begin(),name.end());buf.push_back(0);auto p=::mkdtemp(buf.data());if(!p)throw std::system_error(errno,std::generic_category(),"checkpoint temporary directory");path=p;
#endif
 }
 TemporaryDirectory(const TemporaryDirectory&)=delete;TemporaryDirectory& operator=(const TemporaryDirectory&)=delete;
 ~TemporaryDirectory(){std::error_code ec;fs::remove(path/"checkpoint.tmp",ec);fs::remove(path,ec);}
};
// Atomic replacement on local filesystems supporting same-volume atomic rename.
// Flush and close are checked; this is not an fsync/power-loss durability guarantee.
inline void publish(const fs::path& from,const fs::path& to){
#ifdef _WIN32
 if(!::MoveFileExW(from.c_str(),to.c_str(),MOVEFILE_REPLACE_EXISTING))throw std::system_error(static_cast<int>(::GetLastError()),std::system_category(),"checkpoint replacement");
#else
 if(::rename(from.c_str(),to.c_str())!=0)throw std::system_error(errno,std::generic_category(),"checkpoint replacement");
#endif
}
template<class Write> uint64_t atomic_write(const fs::path& target,Write write){
 ck(!target.empty()&&target.has_filename(),"checkpoint output path required");auto dest=fs::absolute(target);TemporaryDirectory tmp(dest.parent_path());auto file=tmp.path/"checkpoint.tmp";
 std::ofstream out(file,std::ios::binary|std::ios::trunc);ck(bool(out),"checkpoint temporary open");uint64_t n=write(out);out.flush();ck(bool(out),"checkpoint temporary flush");out.close();ck(bool(out),"checkpoint temporary close");ck(fs::file_size(file)==n,"checkpoint temporary size mismatch");publish(file,dest);return n;
}
inline uint64_t save_file(pnet79::Session& s,const fs::path& path){return atomic_write(path,[&](std::ostream& out){return pnet80::save_stream(s,out);});}
inline std::unique_ptr<pnet79::Session> restore_file(const fs::path& path,pnet79::S trace=""){
 if(!trace.empty()){auto t=fs::u8path(trace);std::error_code ec;bool same=fs::equivalent(path,t,ec);ck(!same&&fs::weakly_canonical(path)!=fs::weakly_canonical(t),"checkpoint and trace must differ");}
 std::ifstream in(path,std::ios::binary);ck(bool(in),"checkpoint file open");return pnet80::restore_stream(in,std::move(trace));
}
}
