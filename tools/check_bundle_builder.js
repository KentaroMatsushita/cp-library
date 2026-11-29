// Compare the browser executor against Python-generated code and metadata.
const fs=require('node:fs');
const {compile}=require('../docs/assets/bundle.js');
const fixture=JSON.parse(fs.readFileSync(process.argv[2],'utf8'));
let checked=0;
for(const group of fixture.groups) for(const test of group.cases) {
  const label=`${group.name}: ${test.selected.join(', ')}; includes=${test.keep}`;
  let result, failure;
  try { result=compile(group.data,test.selected,test.keep); } catch(error) { failure=error; }
  if(test.error) {
    if(!failure) throw new Error(label+': expected an error');
  } else {
    if(failure) throw new Error(label+': '+failure.message);
    for(const field of ['code','dependencies','required_includes','unresolved']) {
      const expected=JSON.stringify(test.expected[field]), actual=JSON.stringify(result[field]);
      if(actual!==expected) {
        let offset=0;
        while(offset<Math.min(expected.length,actual?.length||0) && expected[offset]===actual[offset]) ++offset;
        throw new Error(`${label}: ${field} differs at ${offset}; expected ${expected.slice(offset,offset+120)}; got ${actual?.slice(offset,offset+120)}`);
      }
    }
    if(group.name==='lexical-conditional' && result.code.includes('PRIVATE_DO_NOT_PUBLISH'))
      throw new Error('Private content was published');
  }
  ++checked;
}
console.log(`Browser/Python bundle parity passed: ${checked} selections/modes, including lexical, conditional and publication boundaries.`);
