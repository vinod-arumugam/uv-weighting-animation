import { createRoot } from 'react-dom/client'
import App from './Weighting.jsx'
import './style.css'

// Restore the viewer's settings if the published page reloads for a new version.
const start = (saved) => createRoot(document.getElementById('root')).render(<App saved={saved ?? {}} />)
const hot = window.claude?.hot
if (hot?.ready) hot.ready(start)
else start(hot?.data)
