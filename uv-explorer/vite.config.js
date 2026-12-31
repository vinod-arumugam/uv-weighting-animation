import { defineConfig } from 'vite'
import react from '@vitejs/plugin-react'
import { viteSingleFile } from 'vite-plugin-singlefile'

// One self-contained, readable HTML file: opens offline and publishes as is.
export default defineConfig({
  plugins: [react(), viteSingleFile()],
  build: { minify: false },
})
