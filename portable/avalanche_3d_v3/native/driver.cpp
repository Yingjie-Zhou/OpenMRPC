#include "capture.hpp"
#include "core/sgrp_fast_engine_v01.cpp"
#include "fv_field3d_v01.hpp"
#include "xyz_ion_centre_cache_v01.hpp"
#include "planar_readout_reference_v01.hpp"
#include "raw_json_v01.hpp"
#include "portable_fs.hpp"
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sys/stat.h>
#include <unistd.h>
#include <fcntl.h>

int verify_boundaries();

namespace {
namespace fs=mrpcfs;
using Json=p1cold::Json;
constexpr double fine_dt=1e-12, reference_density=2.50347599365e25;
constexpr char native100_sha[]="115bb243903365fa0c895ef4420e16cdc9478f6c1ca3f89cf12939fd21bbe97e";
constexpr char ion_csv_sha[]="678715a05c657077f59b78abe7ac3fd105d6a6f2ef7befde79ad1f60824cdda1";
constexpr char ion_ruling_sha[]="e372cd3d5237b488c9986f53a04177934d05c86cae77b7619e508a12a8ed3d5c";
constexpr std::size_t wire_cap=4000000;
static_assert(sizeof(double)==8&&std::numeric_limits<double>::is_iec559&&
              sizeof(std::array<double,4>)==32&&__BYTE_ORDER__==__ORDER_LITTLE_ENDIAN__,
              "raw waveform requires contiguous IEEE binary64 little endian");

void require(bool ok,const std::string& message) {
    if(!ok)throw std::runtime_error(message);
}
std::string read(const fs::path& path) {
    require(path.is_absolute()&&fs::is_regular_file(path)&&!fs::is_symlink(path),
            "expected absolute regular input: "+path.string());
    const auto size=fs::file_size(path);
    require(size>0&&size<wire_cap,"input decimal byte cap: "+path.string());
    std::string data(size,'\0');
    std::ifstream stream(path,std::ios::binary);
    require(bool(stream.read(&data[0],data.size()))&&stream.peek()==EOF,
            "input read/extent mismatch: "+path.string());
    return data;
}
std::string sha(const std::string& data) {
    unsigned char digest[SHA256_DIGEST_LENGTH];
    SHA256(reinterpret_cast<const unsigned char*>(data.data()),data.size(),digest);
    std::string hex;
    for(auto v:digest){hex.push_back("0123456789abcdef"[v>>4]);hex.push_back("0123456789abcdef"[v&15]);}
    return hex;
}
void write(const fs::path& path,const std::string& data) {
    require(!data.empty()&&data.size()<wire_cap,"output decimal byte cap");
    const int fd=::open(path.c_str(),O_WRONLY|O_CREAT|O_EXCL|O_CLOEXEC|O_NOFOLLOW,0600);
    require(fd>=0,"cannot create new output file: "+path.string());
    std::size_t sent=0;
    while(sent<data.size()) {
        const auto n=::write(fd,data.data()+sent,data.size()-sent);
        if(n<=0) { ::close(fd);throw std::runtime_error("output short write"); }
        sent+=n;
    }
    const int synced=::fsync(fd), closed=::close(fd);
    require(synced==0&&closed==0,"output durability failure");
}
void str(json_object* o,const char* k,const std::string& v) {
    json_object_object_add(o,k,json_object_new_string_len(v.data(),v.size()));
}
void real(json_object* o,const char* k,double v) {
    json_object_object_add(o,k,std::isfinite(v)?json_object_new_double(v):nullptr);
}
void integer(json_object* o,const char* k,std::uint64_t v) {
    json_object_object_add(o,k,json_object_new_int64(v));
}
void boolean(json_object* o,const char* k,bool v) {
    json_object_object_add(o,k,json_object_new_boolean(v));
}
void null(json_object* o,const char* k) { json_object_object_add(o,k,nullptr); }
void native_ok(p1::Status status,const char* message) {
    require(status==p1::Status::ok,std::string(message)+": "+std::to_string(unsigned(status)));
}
p1::Vec3 vector(p1raw::Span input) {
    auto a=p1raw::items(input);
    require(a.size()==3,"primary vector dimension");
    return {p1raw::real(a[0]),p1raw::real(a[1]),p1raw::real(a[2])};
}
using Args=std::map<std::string,std::string>;
Args arguments(int argc,char** argv) {
    const std::set<std::string> allowed={"--config","--config-sha256","--batch","--batch-sha256",
        "--id","--primary","--primary-sha256","--output","--g1-prefix-stop-s"};
    Args args;
    for(int i=1;i<argc;++i) {
        std::string key=argv[i], value;
        const auto eq=key.find('=');
        if(eq!=std::string::npos){value=key.substr(eq+1);key.resize(eq);}
        else { require(i+1<argc,"missing option value");value=argv[++i]; }
        require(allowed.count(key)&&!value.empty()&&args.emplace(key,value).second,
                "unknown, empty or duplicate option: "+key);
    }
    return args;
}
bool token(const std::string& value) {
    return !value.empty()&&value.size()<=128&&
           value.find_first_not_of("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_-")==std::string::npos;
}
struct Event {std::string id,primary,primary_sha256,output;};
void check_output(const fs::path& path) {
    require(path.is_absolute()&&!fs::exists(path)&&!fs::is_symlink(path)&&token(path.filename()),
            "output must be a new event directory");
    const auto parent=fs::canonical(path.parent_path());
    require(parent.string().rfind("/tmp/",0)==0&&parent==path.parent_path(),
            "output must remain under canonical node-private /tmp");
    struct stat st{};
    require(::stat(parent.c_str(),&st)==0&&st.st_uid==::geteuid()&&!(st.st_mode&(S_IWGRP|S_IWOTH)),
            "output parent must belong to this worker");
}
std::vector<Event> events(const Args& args) {
    std::vector<Event> result;
    if(args.count("--batch")) {
        for(auto k:{"--id","--primary","--primary-sha256","--output"})
            require(!args.count(k),"batch and singleton inputs are exclusive");
        const auto bytes=read(args.at("--batch"));
        require(sha(bytes)==args.at("--batch-sha256"),"batch SHA256 mismatch");
        const auto jd=p1cold::parse(bytes);
        const auto root=p1raw::root(bytes);
        require(p1raw::ascii_string(p1raw::member(root,"schema"))=="AVALANCHE_3D_V3_NATIVE_BATCH_V1","batch schema");
        for(auto e:p1raw::items(p1raw::member(root,"events"))) {
            auto get=[&](const char* name){return p1raw::ascii_string(p1raw::member(e,name));};
            result.push_back({get("id"),get("primary"),get("primary_sha256"),get("output")});
        }
    } else {
        require(!args.count("--batch-sha256"),"batch SHA has no batch");
        result.push_back({args.at("--id"),args.at("--primary"),args.at("--primary-sha256"),args.at("--output")});
    }
    require(!result.empty()&&result.size()<=100,"expected 1 through 100 events");
    std::set<std::string> ids, outputs;
    for(const auto& e:result) {
        require(token(e.id)&&ids.insert(e.id).second&&outputs.insert(e.output).second,
                "invalid or duplicate id/output");
        check_output(e.output);
    }
    return result;
}
struct Electrode {
    std::string kind;
    double thickness, er;
};
struct Common {
    unsigned nx,ny,nz;
    double hx,hy,gap,voltage,post,cap,density,max_wall;
    Electrode bottom,top;
    bool prompt,corrected_axial,strict_field;
    std::string scenario,collision,collision_sha,ions,ions_sha,config_sha;
    bool heavy_prefix_probe=false;
    unsigned rep_cap=1024;
    std::uint64_t live_electron_cap=50000000;
};
Common configuration(const Args& args) {
    const auto body=read(args.at("--config"));
    const auto config_sha=sha(body);
    require(config_sha==args.at("--config-sha256"),"native configuration SHA256 mismatch");
    auto doc=p1cold::parse(body);
    const auto root=p1raw::root(body);
    auto word=[&](const char* k){return p1raw::ascii_string(p1raw::member(root,k));};
    auto val=[&](const char* k){return p1raw::real(p1raw::member(root,k));};
    auto vopt=[&](const char* k,double dflt){return p1cold::get(doc.get(),k)?val(k):dflt;};
    auto wopt=[&](const char* k,const char* dflt){return p1cold::get(doc.get(),k)?word(k):std::string(dflt);};
    auto dim=[&](const char* k,unsigned upper){
        auto n=p1raw::u64(p1raw::member(root,k));
        require(n>=4&&n<=upper,std::string("grid range: ")+k);
        return unsigned(n);
    };
    auto plate=[&](const char* k){
        auto node=p1raw::member(root,k);
        auto kind=p1raw::ascii_string(p1raw::member(node,"kind"));
        auto thickness=p1raw::real(p1raw::member(node,"thickness_m"));
        auto er=p1raw::real(p1raw::member(node,"er"));
        require(er>0.&&std::isfinite(thickness/er)&&
                ((kind=="resistive"&&thickness>0.)||(kind=="metal_dirichlet"&&thickness==0.)),
                std::string("invalid electrode: ")+k);
        return Electrode{kind,thickness,er};
    };
    const auto mode=word("run_mode");
    const bool prompt=mode=="prompt_electron_clear";
    require(prompt||mode=="full_ion_drift","unknown run mode");
    const auto axial=wopt("axial_interpolation","corrected");
    require(axial=="corrected"||axial=="frozen_v2","unknown axial interpolation");
    const auto vd=wopt("high_field_policy", "EXPLICIT_BOUNDARY_HOLD_506TD_SENSITIVITY_ONLY");
    require(vd=="EXPLICIT_BOUNDARY_HOLD_506TD_SENSITIVITY_ONLY"||vd=="STRICT_UNSUPPORTED_ABOVE_DOMAIN","unknown high field policy");
    Common c{dim("nx",256),dim("ny",256),dim("nz",512),val("Lx_m")/2.,val("Ly_m")/2.,
             val("gap_m"),val("voltage_V"),vopt("post_clear_ion_s",0.),val("max_time_s"),
             vopt("number_density_m3",reference_density),vopt("max_numeric_wall_s",4500.),
             plate("bottom"),plate("top"),prompt,axial=="corrected",vd=="STRICT_UNSUPPORTED_ABOVE_DOMAIN",
             wopt("ion_scenario","REFINE02_WORKING"),word("collision_dir"),word("collision_manifest_sha256"),
             word("ion_coefficient_csv"),word("ion_coefficient_csv_sha256"),config_sha};
    if(p1cold::get(doc.get(),"rep_cap")){
        auto n=p1raw::u64(p1raw::member(root,"rep_cap"));
        require(n>=2 && n<=65536,"rep_cap outside [2,65536]");
        c.rep_cap=unsigned(n);
    }
    if(p1cold::get(doc.get(),"live_electron_cap")){
        c.live_electron_cap=p1raw::u64(p1raw::member(root,"live_electron_cap"));
        require(c.live_electron_cap<=(1ULL<<53),"inexact live_electron_cap");
    }
    require(c.nx*c.ny*(c.nz+1)<=4u*1024u*1024u&&c.hx>0.&&c.hy>0.&&c.gap>0.&&c.voltage>0.&&c.density>0.&&
            c.cap>0.&&c.max_wall>0.&&c.post>=0.&&c.post<=c.cap&&(c.prompt||c.post==0.),
            "invalid simulation geometry, voltage, density or run time");
    require(std::ceil(c.cap/fine_dt)<=100000001.,"maximum physical time exceeds the 1ps wire envelope");
    if(args.count("--g1-prefix-stop-s")){
        require(args.at("--g1-prefix-stop-s")=="2e-12"&&!args.count("--batch")&&
            !c.prompt&&c.nx==48&&c.ny==48&&c.nz==96&&c.hx==200e-6&&c.hy==200e-6&&
            c.gap==150e-6&&c.voltage==1950.&&c.post==0.&&c.cap==1e-4&&c.corrected_axial&&
            c.bottom.thickness==570e-6&&c.top.thickness==570e-6&&c.bottom.er==5.5&&c.top.er==5.5&&
            c.collision_sha==native100_sha&&c.density==reference_density&&c.ions_sha==ion_csv_sha&&
            c.scenario=="REFINE02_WORKING"&&!c.strict_field&&
            args.at("--primary-sha256")=="0f26de2bb0365dee1c53ee2da6ad10d5884c22405e78a4b54f370e749d6b59d9",
            "G1 diagnostic requires the exact historical heavy input and controls");
        c.heavy_prefix_probe=true;
    }
    const fs::path collider(c.collision);
    require(collider.is_absolute()&&fs::canonical(collider)==collider&&fs::is_directory(collider),"collision directory not canonical");
    const auto manifest=read(collider/"MANIFEST31.json");
    require(sha(manifest)==c.collision_sha,"collision manifest SHA256 mismatch");
    const auto files=p1raw::items(p1raw::member(p1raw::root(manifest),"files"));
    std::set<std::string> seen;
    for(auto record:files) {
        const fs::path old(p1raw::ascii_string(p1raw::member(record,"path")));
        const auto name=old.filename().string();
        require(!name.empty()&&name!="."&&name!=".."&&seen.insert(name).second,"collision manifest has unsafe/duplicate entry");
        const auto payload=read(collider/name);
        require(payload.size()==p1raw::u64(p1raw::member(record,"bytes"))&&
                sha(payload)==p1raw::ascii_string(p1raw::member(record,"SHA256")),
                "collision body identity mismatch: "+name);
    }
    require(seen.count("meta.tsv")&&sha(read(c.ions))==c.ions_sha,"gas transport table identity mismatch");
    return c;
}
struct Calendar {
    p1::PrimaryBatch batch;
    std::string id,launch,state;
    std::vector<p1::PrimaryBirth> births;
    std::uint64_t electrons=0,outside=0;
    double last_birth=0.;
    json_object* source=nullptr;
};
void calendar(Calendar& c,const std::string& body,json_object* doc,const Common& common) {
    const auto root=p1raw::root(body);
    auto get=[&](const char* name){return p1raw::ascii_string(p1raw::member(root,name));};
    require(get("schema")=="P1_PRIMARY_BATCH_JSON_V03","primary schema mismatch");
    c.id=get("case_id");c.launch=get("initial_electron_launch");c.source=doc;
    require(c.launch=="legacy_v04_archived_calendar"||
            c.launch=="isotropic_rz_new_independent_seeds_0p1_eV","unsupported primary launch policy");
    c.batch.primary_seed=p1raw::u64(p1raw::member(root,"primary_seed"));
    const auto seeds=p1raw::member(root,"seeds");
    auto seed=[&](const char* name){return p1raw::u64(p1raw::member(seeds,name));};
    c.batch.seeds={seed("namespace_seed"),seed("collision"),seed("mean"),seed("resample"),seed("tail")};
    const auto gap_id=p1raw::u64(p1raw::member(root,"gap"));
    require(gap_id<=std::numeric_limits<decltype(c.batch.gap)>::max(),"source gap index");
    c.batch.gap=gap_id;
    std::uint64_t positive=0;
    for(auto node:p1raw::items(p1raw::member(root,"births"))) {
        p1::PrimaryBirth b;
        auto natural=[&](const char* name){return p1raw::u64(p1raw::member(node,name));};
        b.original_row=natural("original_row");b.cluster_id=natural("cluster_id");
        b.vertex_id=natural("vertex_id");b.pair_id=natural("pair_id");
        const auto species=p1raw::ascii_string(p1raw::member(node,"species"));
        const bool electron=species=="electron";
        require(electron||species=="positive_effective","primary species");
        b.species=electron?p1::Species::electron:p1::Species::positive_effective;
        b.position_m=vector(p1raw::member(node,"position_m"));
        b.direction=vector(p1raw::member(node,"direction"));
        b.time_s=p1raw::real(p1raw::member(node,"time_s"));
        b.energy_eV=p1raw::real(p1raw::member(node,"energy_eV"));
        b.particle_weight=p1raw::real(p1raw::member(node,"particle_weight"));
        require(b.time_s>=0.&&b.energy_eV>=0.&&b.particle_weight>0.,"invalid primary time, energy or weight");
        c.last_birth=std::max(c.last_birth,b.time_s);
        const auto p=b.position_m;
        const bool out=std::abs(p.x)>common.hx||std::abs(p.y)>common.hy||p.z<0.||p.z>common.gap;
        if(electron) {
            ++c.electrons;
            c.outside+=out;
        } else {
            ++positive;
        }
        c.births.push_back(b);
    }
    require(c.births.size()==p1raw::u64(p1raw::member(root,"particle_count")),"primary count mismatch");
    auto* status=p1cold::get(doc,"status");
    if(c.outside)c.state="OUT_OF_BOX_PRIMARY_REJECTED";
    else if(c.electrons!=positive)c.state="SOURCE_COUNT_CLOSURE_REJECTED";
    else if(c.births.empty())c.state="TRUE_ZERO_PRIMARY";
    else c.state="READY_NONZERO";
    if(status)require(get("status")==c.state,"typed primary status differs from native coordinate audit");
}

struct FieldObservation {
    p1field::Field3D* xyz;
    p1::FieldServices original;
    double density,max_gauss=0.,max_X=0.,max_metal=0.;
    std::uint64_t solves=0;
    p1::FieldServices services() {
        p1::FieldServices v=original;
        v.context=this;
        v.grid=[](void* c,p1::GridView* g) {
            auto& s=*static_cast<FieldObservation*>(c);
            return s.original.grid(s.original.context,g);
        };
        v.solve=[](void* c,const double* q,std::uint64_t n,const double* b,const double* t,
                   std::uint64_t nf,std::uint64_t epoch,std::uint64_t* out) {
            auto& s=*static_cast<FieldObservation*>(c);
            auto status=s.original.solve(s.original.context,q,n,b,t,nf,epoch,out);
            if(status!=p1::Status::ok)return status;
            ++s.solves;
            const auto r=s.xyz->diagnostics.normalized_node_gauss_error;
            if(!std::isfinite(r)||r>1e-8)return p1::Status::charge_budget_stop;
            s.max_gauss=std::max(s.max_gauss,r);
            if(s.xyz->metal_bottom)for(std::size_t i=0;i<s.xyz->nxy;++i)
                s.max_metal=std::max(s.max_metal,std::abs(s.xyz->delta[i]));
            if(s.xyz->metal_top)for(std::size_t i=s.xyz->nz*s.xyz->nxy;i<s.xyz->nnode;++i)
                s.max_metal=std::max(s.max_metal,std::abs(s.xyz->delta[i]));
            return status;
        };
        v.sample=[](void* c,p1::Vec3 p,std::uint64_t epoch,p1::FieldSample* out) {
            auto& s=*static_cast<FieldObservation*>(c);
            p1::FieldSample value;
            if(!out)return p1::Status::invalid_layout;
            const auto status=s.original.sample(s.original.context,p,epoch,&value);
            if(status!=p1::Status::ok)return status;
            const auto magnitude=std::hypot(std::hypot(value.electric_V_m.x,value.electric_V_m.y),value.electric_V_m.z);
            const auto X=magnitude/s.density/1e-21;
            if(!std::isfinite(X))return p1::Status::nonfinite;
            s.max_X=std::max(s.max_X,X);
            *out=value;
            return p1::Status::ok;
        };
        v.stencil=[](void* c,p1::Vec3 p,std::uint64_t epoch,p1::Stencil* out) {
            auto& s=*static_cast<FieldObservation*>(c);
            return s.original.stencil(s.original.context,p,epoch,out);
        };
        if(original.sample_prepared)v.sample_prepared=[](void* c,const p1::Stencil* stencil,
                                                          std::uint64_t epoch,p1::FieldSample* out) {
            auto& s=*static_cast<FieldObservation*>(c);
            return s.original.sample_prepared(s.original.context,stencil,epoch,out);
        };
        return v;
    }
};

json_object* waveform(const fs::path& out,const char* name,const void* raw,std::size_t rows,
                      std::initializer_list<const char*> names) {
    const auto width=sizeof(double)*names.size();
    const auto count=width*rows;
    require(rows>0,"empty emitted waveform");
    auto* spec=json_object_new_object();
    integer(spec,"bytes",count);
    integer(spec,"rows",rows);
    auto* columns=json_object_new_array();
    for(auto col:names)json_object_array_add(columns,json_object_new_string(col));
    json_object_object_add(spec,"columns",columns);
    auto chunk=[&](json_object* record,const std::string& filename,std::size_t first,std::size_t n){
        const std::string bytes(static_cast<const char*>(raw)+first*width,n*width);
        write(out/filename,bytes);
        str(record,"name",filename);integer(record,"bytes",bytes.size());
        str(record,"sha256",sha(bytes));integer(record,"rows",n);
    };
    if(count<wire_cap)chunk(spec,name,0,rows);
    else{
        auto* shards=json_object_new_array();
        const auto capacity=(wire_cap-1)/width;
        for(std::size_t first=0,j=0;first<rows;first+=capacity,++j){
            auto* record=json_object_new_object();
            const auto filename=std::string(name)+"."+std::to_string(j);
            chunk(record,filename,first,std::min(rows-first,capacity));
            integer(record,"first_row",first);
            json_object_array_add(shards,record);
        }
        json_object_object_add(spec,"shards",shards);
    }
    return spec;
}

// Match the legacy Python overlap integrator's separate multiply and addition.
std::vector<std::array<double,3>> uniform(const oblique::Capture& capture,double& remainder) {
    std::size_t index=0;
    std::array<double,3> integral{};
    std::vector<std::array<double,3>> output;
    const auto end=capture.rows.back()[0];
    require(end>0.&&end<=1.001e-4,"invalid final waveform support");
    const auto n=std::ceil(end/fine_dt);
    require(n<=100000001.,"uniform waveform outside declared count envelope");
    output.reserve(std::size_t(n));
    auto emit=[&](double dt){
        std::array<double,3> row;
        for(unsigned c=0;c<3;++c)row[c]=integral[c]/dt;
        output.push_back(row);
    };
    double previous=0.;
    for(std::size_t i=1;i<capture.rows.size();++i){
        const auto& row=capture.rows[i];
        const double t=row[0];
        require(t>previous,"nonmonotonic captured native interval");
        const double width=std::min(t,double(index+1)*fine_dt)-previous;
        for(unsigned c=0;c<3;++c){
            volatile double contribution=row[c+1]*width;
            integral[c]+=contribution;
        }
        while(t>=double(index+1)*fine_dt){
            emit(fine_dt);
            ++index;
            const double dt=std::min(t,double(index+1)*fine_dt)-double(index)*fine_dt;
            for(unsigned c=0;c<3;++c)integral[c]=row[c+1]*dt;
        }
        previous=t;
    }
    remainder=previous-double(index)*fine_dt;
    if(remainder>0.)emit(remainder);
    return output;
}

void metrics(json_object* r,const p1::Engine& e,const FieldObservation& field,const oblique::Capture& capture) {
    real(r,"electron_anode_n",e.outward[5][0]);real(r,"electron_cathode_n",e.outward[4][0]);
    double lateral=0.;
    auto* lateral_faces=json_object_new_array();
    for(unsigned f=0;f<4;++f){lateral+=e.outward[f][0];json_object_array_add(lateral_faces,json_object_new_double(e.outward[f][0]));}
    json_object_object_add(r,"electron_lateral_faces_n",lateral_faces);
    real(r,"electron_lateral_n",lateral);real(r,"ionization_pairs_n",e.ionization);
    real(r,"attachment_n",e.attachment);real(r,"recombined_pairs_n",e.recombination);
    real(r,"live_electron_n",e.electrons->live_number());integer(r,"pending_primary_electrons",e.pending_primary_electrons);
    real(r,"tail_retired_electron_n",e.electron_tail_retired_n);
    real(r,"max_charge_relative_residual",e.max_charge_relative_residual_observed);
    real(r,"max_Gauss_residual",field.max_gauss);real(r,"max_true_NL",e.full_max_true_NL);
    real(r,"max_abs_metal_perturbation_V",field.max_metal);
    real(r,"lateral_escape_e",lateral);
    real(r,"physical_residual_induced_C_bound",e.ledger.unresolved_induced_C_bound);
    real(r,"physical_residual_ion_n",e.ledger.live_n[1]+e.ledger.live_n[2]);
    real(r,"max_accepted_ion_mass_residual",e.full_max_number_residual);
    real(r,"max_X_Td",std::max({field.max_X,e.max_X_seen,e.telemetry.max_local_X_Td_observed}));
    real(r,"ion_coefficient_supported_X_Td",p1ion::ruling_upper_Td);
    real(r,"ion_number_time_above_bound_n_s",e.telemetry.ion_number_time_above_s.value);
    integer(r,"steps",e.steps);integer(r,"field_solves",field.solves);
    integer(r,"collisions",e.collisions);integer(r,"null_collisions",e.nulls);
    real(r,"numeric_electron_s",e.profile_electron);real(r,"numeric_field_s",e.profile_field);
    real(r,"numeric_ion_s",e.profile_ion_inclusive);
    real(r,"numeric_ion_diffusion_s",e.full_diffusion_s);real(r,"numeric_ion_drift_s",e.full_drift_s);
    real(r,"numeric_ion_reaction_s",e.full_reaction_s);
    const double n=capture.arrival_n.value;
    const std::array<double,3> first={capture.arrival_x.value,capture.arrival_y.value,capture.arrival_z.value};
    const std::array<double,3> second={capture.arrival_xx.value,capture.arrival_yy.value,capture.arrival_zz.value};
    constexpr const char* axes[3]={"x","y","z"};
    for(unsigned i=0;i<3;++i) {
        const std::string mean=std::string("electron_anode_centroid_")+axes[i]+"_m";
        const std::string rms=std::string("electron_anode_rms_")+axes[i]+"_m";
        const std::string generic_mean=std::string("centroid_")+axes[i]+"_m";
        const std::string generic_rms=std::string("spread_")+axes[i]+"_m";
        if(n==0.){null(r,mean.c_str());null(r,rms.c_str());null(r,generic_mean.c_str());null(r,generic_rms.c_str());continue;}
        const double m=first[i]/n, spread=i==2?0.:std::sqrt(std::max(0.,second[i]/n-m*m));
        real(r,mean.c_str(),m);real(r,rms.c_str(),spread);real(r,generic_mean.c_str(),m);real(r,generic_rms.c_str(),spread);
    }
    str(r,"centroid_spread_scope","charge_weighted_electron_anode_arrivals_in_local_gas_coordinates");
}

bool run_event(const Common& common,const Event& item) {
    const fs::path out=item.output;
    const auto body=read(item.primary);
    require(sha(body)==item.primary_sha256,"primary SHA256 mismatch: "+item.id);
    auto doc=p1cold::parse(body);
    Calendar c;
    calendar(c,body,doc.get(),common);
    require(::mkdir(out.c_str(),0700)==0,"cannot create new event output directory: "+out.string());
    Json report(json_object_new_object());auto* r=report.get();
    str(r,"schema","AVALANCHE_3D_V3_NATIVE_EVENT_V1");str(r,"id",item.id);str(r,"case_id",c.id);
    str(r,"primary_sha256",item.primary_sha256);str(r,"initial_electron_launch",c.launch);
    str(r,"collision_manifest_sha256",common.collision_sha);str(r,"ion_coefficient_csv_sha256",common.ions_sha);
    str(r,"config_sha256",common.config_sha);str(r,"transport_initial_electron_launch","legacy_v04_archived_calendar");
    str(r,"ion_policy",common.scenario);str(r,"high_field_policy",common.strict_field?
         "STRICT_UNSUPPORTED_ABOVE_DOMAIN":"EXPLICIT_BOUNDARY_HOLD_506TD_SENSITIVITY_ONLY");
    str(r,"run_mode",common.prompt?"prompt_electron_clear":"full_ion_drift");
    str(r,"phase_scope",common.prompt?"electron_clear_prompt_signal_only":"full_ion_drift");
    boolean(r,"ion_tail_simulated",false);
    real(r,"gap_m",common.gap);real(r,"Lx_m",common.hx*2.);real(r,"Ly_m",common.hy*2.);
    str(r,"bottom_electrode_kind",common.bottom.kind);str(r,"top_electrode_kind",common.top.kind);
    real(r,"bottom_thickness_m",common.bottom.thickness);real(r,"top_thickness_m",common.top.thickness);
    real(r,"bottom_er",common.bottom.er);real(r,"top_er",common.top.er);
    const p1field::PlanarReadout reference(common.gap,common.bottom.thickness,common.top.thickness,
                                           common.bottom.er,common.top.er);
    real(r,"E_ref_inv_m",reference.gradient_high());
    real(r,"reference_weighting_field_per_m",reference.gradient_high());
    real(r,"weighting_gradient_high_per_m",reference.gradient_high());
    integer(r,"rep_cap",common.rep_cap);
    integer(r,"live_electron_cap",common.live_electron_cap);
    boolean(r,"macro_count_rate_qualified",false);boolean(r,"science_complete",false);
    integer(r,"n_primary_e",c.electrons);integer(r,"out_of_box_primary_e",c.outside);
    integer(r,"out_of_box_primary_e_count",c.outside);integer(r,"native_birth_rows",c.births.size());
    integer(r,"n_primary_positive",c.births.size()-c.electrons);
    integer(r,"nx",common.nx);integer(r,"ny",common.ny);integer(r,"nz_cells",common.nz);real(r,"voltage_V",common.voltage);
    real(r,"last_birth_s",c.last_birth);
    for(auto key:{"angle_deg","n_clusters","t_mid_s"})
        if(auto* value=p1cold::get(doc.get(),key))json_object_object_add(r,key,json_object_get(value));
    auto save=[&](bool ok,const char* state,const char* why) {
        str(r,"status",state);str(r,"stop_reason",why);
        const bool zero=c.state=="TRUE_ZERO_PRIMARY", complete=std::string(state)=="COMPLETE";
        boolean(r,"admissible_for_downstream",complete||zero);
        boolean(r,"is_true_zero",zero);
        if(!complete){null(r,"waveform");null(r,"waveform_1ps");null(r,"legacy_waveform");}
        const auto bytes=std::string(json_object_to_json_string_ext(r,JSON_C_TO_STRING_PLAIN))+"\n";
        write(out/"RESULT.json",bytes);
        return ok;
    };
    if(c.state!="READY_NONZERO") {
        boolean(r,"native_engine_created",false);null(r,"waveform");null(r,"legacy_waveform");
        real(r,"native_wall_s",0.);real(r,"native_process_CPU_s",0.);real(r,"post_wall_s",0.);
        return save(true,c.state.c_str(),c.state.c_str());
    }
    try {
        // These options match the frozen v2c one-gap CLI; only the box and
        // prompt end observer differ.
        const std::string default_opts=R"({"mode":"XYZ","ess_resample_fraction":0.75,"compact_output_policy":"R06_SEGMENTED_EMISSION_ONLY_V01","electron_tail_retirement_fraction":1e-15,"electron_kernel_id":"R06_ESS_SEGMENTED_OUTPUT_PHYSICAL_TAIL_V01","ion_transport_timing_mode":"REFINE02_LIVE_1PS_ELECTRON_1NS_TAIL","baseline_constant_fastpath":0,"validate_workspace_once":0,"age_aware_multirate":0,"ion_electron_dt_s":1e-12,"ion_tail_max_dt_s":1e-9,"field_dt_s":1e-12,"electron_output_dt_s":2e-12,"ion_dt_s":1e-9,"max_numeric_wall_s":4500,"electron_ion_substep":1,"diag_limiter":0,"v02_higher_order":1,"v02_tail_guard":1,"v02_variant":"R12G_V02_TAIL_REGROWTH_ESS"})";
        auto opts=p1cold::parse(default_opts);
        real(opts.get(),"max_numeric_wall_s",common.max_wall);
        const std::string options=json_object_to_json_string_ext(opts.get(),JSON_C_TO_STRING_PLAIN);
        p1ion::Policy ions(common.ions,common.scenario,common.density,common.strict_field?
                           p1ion::HighFieldPolicy::strict_unsupported:
                           p1ion::HighFieldPolicy::explicit_boundary_hold_gate3_only,3,ion_ruling_sha);
        p1field::Field3D xyz(common.nx,common.ny,common.nz,
                             {-common.hx,-common.hy,0.},{common.hx,common.hy,common.gap},common.voltage,
                             p1::TransverseFieldBoundary::periodic_fft,common.bottom.thickness,common.top.thickness,
                             common.bottom.er,common.top.er);
        xyz.corrected_axial_bracket=common.corrected_axial;
        FieldObservation field{&xyz,xyz.services(),common.density};
        p1field::PlanarReadout readout(common.gap,common.bottom.thickness,common.top.thickness,
                                     common.bottom.er,common.top.er);
        p1::Services services;
        services.field=field.services();services.readout=readout.services();services.ions=ions.services();
        p1::Config config;
        config.gap_V=common.voltage;config.gap_m=common.gap;config.representatives=common.rep_cap;config.integer_limit=1024;
        config.launch=p1::InitialElectronLaunch::legacy_v04_archived_calendar;
        config.native_collision_manifest={common.collision.data(),common.collision.size()};
        config.numerical_config_json={options.data(),options.size()};
        config.max_samples=2048;
        c.batch.births=c.births.data();c.batch.count=c.births.size();c.batch.case_id={c.id.data(),c.id.size()};
        c.batch.primary_bytes_sha256={item.primary_sha256.data(),item.primary_sha256.size()};
        p1::Engine* raw=nullptr;
        auto create=p1::engine_create(&config,&c.batch,&services,&raw);
        integer(r,"engine_create_status",unsigned(create));
        if(create!=p1::Status::ok) {
            boolean(r,"native_engine_created",false);str(r,"native_error",p1_engine_last_error_v01());
            return save(false,"TYPED_STOP","NATIVE_ENGINE_CREATE_STOP");
        }
        boolean(r,"native_engine_created",true);
        std::unique_ptr<p1::Engine,decltype(&p1::engine_destroy)> engine(raw,p1::engine_destroy);
        auto& e=*engine;
        const p1::Vec3* centres=nullptr;
        std::uint64_t centre_count=0;p1::Text points_sha{};
        native_ok(p1::engine_ion_centres_v1(&e,&centres,&centre_count,&points_sha),"ion centres");
        p1field::IonCentreCacheXYZV1 cache(xyz,centres,centre_count);
        const auto sampler=cache.services();
        native_ok(p1::engine_bind_ion_centre_sampler_v1(&e,&sampler),"current-epoch ion sampler");
        const auto envelope=ions.transport_envelope();
        require(envelope.first>0.&&envelope.second>0.,"frozen ion transport envelope unavailable");
        const auto live=cache.live_operands(envelope.first,envelope.second);
        native_ok(p1::engine_bind_live_ion_operands(&e,&live),"subset sampler");

        oblique::Capture capture;
        capture.rows.reserve(5015+c.births.size());
        capture.stop_at_clear=common.prompt;
        e.prompt_capture=&capture;
        e.live_electron_cap=double(common.live_electron_cap);
        p1::StepReceipt receipt;
        const auto status=p1::engine_advance(&e,common.heavy_prefix_probe?2e-12:common.cap,&receipt);
        real(r,"native_wall_s",receipt.wall_s);real(r,"native_process_CPU_s",receipt.process_cpu_s);
        integer(r,"engine_status",unsigned(status));
        if(status!=p1::Status::ok) {
            const std::string native_error=p1_engine_last_error_v01();
            str(r,"native_error",native_error);
            std::string detail;
            if(receipt.typed_detail_json.data)detail.assign(receipt.typed_detail_json.data,receipt.typed_detail_json.size);
            if(!detail.empty())str(r,"native_detail",detail);
            metrics(r,e,field,capture);
            if(status==p1::Status::resource_stop && common.live_electron_cap &&
               std::string(e.operation)=="NUMERIC_STOP_LIVE_ELECTRON_CAP" &&
               e.electrons->live_number()>=common.live_electron_cap)
                return save(true,"NUMERIC_STOP_LIVE_ELECTRON_CAP","NUMERIC_STOP_LIVE_ELECTRON_CAP");
            if(status==p1::Status::partial_unresolved&&receipt.phase==p1::Phase::typed_stop&&
               native_error.compare(0,37,"electron_population: typed_status_14\n")==0&&!detail.empty()){
                const auto d=p1cold::parse(detail);
                if(p1cold::text(d.get(),"operation")=="electron_population"&&
                   p1cold::number(d.get(),"status",0.)==14.){
                    integer(r,"native_status_code",14);
                    return save(true,"NATIVE_TYPED_STOP_14","NATIVE_TYPED_STOP_14");
                }
            }
            return save(false,"TYPED_STOP","NATIVE_ENGINE_STOP");
        }
        if(common.heavy_prefix_probe){
            require(e.now==2e-12&&capture.rows.back()[0]==e.now&&capture.clear_s<0.,
                    "G1 diagnostic cutoff or native observation mismatch");
            real(r,"t_final_s",e.now);
            metrics(r,e,field,capture);
            json_object_object_add(r,"g1_prefix_waveform",waveform(out,"g1_prefix_current.f64le",
               capture.rows.data(),capture.rows.size(),{"time_s","total_A","electron_A","ion_A"}));
            return save(true,"G1_PREFIX_DIAGNOSTIC_COMPLETE","FIXED_2PS_READ_ONLY_WITNESS");
        }
        if(capture.clear_s<0.)return save(false,"TYPED_STOP","PHYSICAL_TIME_CAP_BEFORE_ELECTRON_CLEAR");
        require(capture.clear_s>=c.last_birth&&e.pending_primary_electrons==0&&
                e.electrons->live_number()==0.&&!std::isfinite(e.primaries->next_time_s()),"native clear frontier failed");
        require(!common.prompt||capture.clear_s==e.now,"prompt run advanced after the clear observer");
        if(!common.prompt&&receipt.phase!=p1::Phase::finished)
            return save(false,"TYPED_STOP","PHYSICAL_TIME_CAP_BEFORE_ION_TAIL_COMPLETION");
        real(r,"electron_clear_s",capture.clear_s);real(r,"t_electron_clear_s",capture.clear_s);
        real(r,"Q_ind_e_C",capture.prompt_electron_C.value);
        if(common.prompt)real(r,"Q_ind_total_clear_C",e.readout_produced_audit[1].value);
        integer(r,"clear_row_index",capture.clear_index);
        const auto view=e.compact->view();
        require(view.sample_count>1&&view.readouts==2&&view.times_s[view.sample_count-1]==e.now,
                "native compact support endpoint missing");
        std::vector<std::array<double,3>> old;
        old.reserve(view.sample_count);
        for(std::size_t i=0;i<view.sample_count;++i)
            old.push_back({view.times_s[i],view.induced_current_A[2*i],view.induced_current_A[2*i+1]});
        const auto stop=capture.clear_s+common.post;
        if(common.prompt&&stop>common.cap)return save(false,"TYPED_STOP","PHYSICAL_TIME_CAP_AFTER_ELECTRON_CLEAR");
        const auto start=std::chrono::steady_clock::now();
        e.full_active_wall_start=start;
        unsigned empty_steps=0;
        if(common.prompt)while(e.now<stop){
            ++empty_steps;
            const double next=std::min(stop,capture.clear_s+double(empty_steps)*fine_dt);
            require(next>e.now,"post-clear step must advance");
            const auto dt=next-e.now;
            native_ok(e.electrons->advance_empty_frontier(next),"forward empty electron frontier");
            capture.start_ion();
            e.operation="prompt_post_clear_ion_baseline";e.move_ions_live(dt);
            e.now=next;
            e.refresh_field();e.check_charge();++e.steps;
            capture.complete_interval(next);
        }
        metrics(r,e,field,capture);
        boolean(r,"ion_tail_simulated",!common.prompt);
        integer(r,"post_clear_empty_electron_steps",empty_steps);
        integer(r,"post_clear_electron_flights",0);
        real(r,"post_wall_s",common.prompt?std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count():0.);
        real(r,"t_final_s",e.now);real(r,"post_clear_s",e.now-capture.clear_s);
        real(r,"Q_ind_total_final_C",e.readout_produced_audit[1].value);
        real(r,"Q_ind_total_C",e.readout_produced_audit[1].value);
        real(r,"bottom_Q_ind_total_C",e.readout_produced_audit[0].value);
        real(r,"top_Q_ind_total_C",e.readout_produced_audit[1].value);
        require(e.now==capture.rows.back()[0],"native waveform terminal clock mismatch");
        real(r,"ion_baseline_A",capture.rows.back()[3]);integer(r,"post_row_index",capture.rows.size()-1);
        if(common.prompt)
            str(r,"ion_baseline_type","native_signed_ion_current_average_over_last_resolved_approximately_1ps_bin");
        double remainder=0.;
        const auto current=uniform(capture,remainder);
        real(r,"uniform_grid_step_s",fine_dt);real(r,"uniform_end_s",e.now);real(r,"last_truncated_bin_s",remainder);
        double peak=0., sign=1.;
        for(const auto& row:current)if(std::abs(row[0])>peak){peak=std::abs(row[0]);sign=std::copysign(1.,row[0]);}
        double crossing=std::numeric_limits<double>::quiet_NaN();
        if(peak>0.)for(std::size_t i=0;i<current.size();++i)if(sign*current[i][0]>=.1*peak){
            crossing=std::min(e.now,double(i+1)*fine_dt);
            break;
        }
        real(r,"I_pk_A",peak);real(r,"I_pk_signed_A",sign*peak);real(r,"t_cf10_s",crossing);
        str(r,"t_cf10_semantics","first_1ps_bin_right_endpoint_at_10pct_of_peak_polarity");
        json_object_object_add(r,"waveform_1ps",waveform(out,"current_1ps.f64le",current.data(),
                      current.size(),{"total_A","electron_A","ion_A"}));
        str(r,"waveform_semantics","t0 zero row; subsequent current interval means on exact native clock frontiers");
        str(r,"readout_port","planar_z_high_outer_electrode");
        json_object_object_add(r,"waveform",waveform(out,"induced_current.f64le",capture.rows.data(),
            capture.rows.size(),{"time_s","induced_current_A","induced_current_electron_A","induced_current_ion_A"}));
        json_object_object_add(r,"legacy_waveform",waveform(out,"native_compact_current.f64le",old.data(),
            old.size(),{"time_s","bottom_A","top_A"}));
        return save(true,"COMPLETE",common.prompt?(capture.controlled_retirement?
                    "ELECTRON_CLEAR_CONTROLLED_RETIREMENT":"ELECTRON_CLEAR_NATURAL"):"ION_TAIL_NATIVE_COMPLETE");
    } catch(p1::Status status) {
        integer(r,"engine_status",unsigned(status));
        return save(false,"TYPED_STOP","NATIVE_POST_CLEAR_STOP");
    } catch(const std::exception& error) {
        str(r,"native_error",error.what());
        return save(false,"TYPED_STOP","DRIVER_OR_NATIVE_CONTRACT_STOP");
    }
}
} // namespace

int main(int argc,char** argv) {
    try {
        if(argc==2&&std::string(argv[1])=="--boundary-self-test")return verify_boundaries();
        const auto args=arguments(argc,argv);
        const auto common=configuration(args);
        for(const auto& event:events(args))if(!run_event(common,event))return 2;
        return 0;
    } catch(const std::exception& e) {
        std::cerr<<"avalanche v3 input: "<<e.what()<<"\n";
        return 1;
    }
}
