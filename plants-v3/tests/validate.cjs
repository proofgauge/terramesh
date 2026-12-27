// Install gltf-validator locally, then run this file from the project root.
const fs = require('node:fs')
const validator = require('gltf-validator')

async function run() {
    const files = fs.readdirSync('models').filter(s => s.endsWith('.glb'))
    if (files.length !== 13) throw Error('Expected 13 species')
    for (const file of files) {
        const bytes = new Uint8Array(fs.readFileSync('models/' + file))
        const report = await validator.validateBytes(bytes, {uri:file})
        const v = report.issues
        console.log(file, v.numErrors, v.numWarnings, ...new Set(v.messages.map(x => x.code)))
        if (v.numErrors || v.numWarnings) {
            console.error(v.messages)
            process.exitCode = 1
        }
    }
}
run().catch(error => { console.error(error); process.exitCode = 1 })
