// Node.js >=18. Deterministic recent-proof replay from immutable verified Git blobs.
// Run from the root of a clone with the recorded research branch fetched.
// Does not run physical integrations, request a confirmation set, or write repository data.
const {execFileSync}=require('child_process');
const {createHash}=require('crypto');
const vm=require('vm');
const REF="8ab39932c52a8ee34b26fae8b675c9c9ac3dbd2d";
const rows=[
  {
    "path": "final_20261231/ROUND_161_ADAPTIVE_IR_ENERGY_NECESSITY/verify_adaptive_ir.js",
    "sha": "4817802b7d26e775efa7ac891e06e85974ae61c4"
  },
  {
    "path": "final_20261231/ROUND_162_COLLECTIVE_STATIONARY_CANCELLATION_AUDIT/verify_adaptive_rational.js",
    "sha": "e4e5cba4159d4759518787d564a70827277537a5"
  },
  {
    "path": "final_20261231/ROUND_164_POSTERIOR_JOINT_FIELD_GRADIENT_THERMAL_MATRIX/verify_posterior_algebra.js",
    "sha": "fe79b201fd0b7031d908363ed6b5396983c025e9"
  },
  {
    "path": "final_20261231/ROUND_165_M2_HANDEDNESS_CALIBRATION/verify_calibration.js",
    "sha": "95d8b77dc7cf4952e15c3d667e3a824a959b9d62"
  }
];
function blobHash(b){return createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');}
const reports=[];
for(const r of rows){
 const b=execFileSync('git',['show',REF+':'+r.path],{maxBuffer:1048576});
 const actual=blobHash(b);
 if(actual!==r.sha) throw new Error('Pinned blob mismatch: '+r.path+' '+actual);
 let log=[];
 vm.runInNewContext(b.toString('utf8'),{console:{log:x=>log.push(String(x))}},{filename:r.path,timeout:5000});
 const output=JSON.parse(log.join('\n'));
 reports.push({path:r.path,sha:actual,output});
}
console.log(JSON.stringify({ref:REF,hashes_verified:reports.length,checks:'10 + 8 + 12 + 42 deterministic arithmetic guards; not physical trials',reports},null,2));
