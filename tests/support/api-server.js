// Serves the site's Vercel handlers over a real local connection, for tests of
// what only a connection shows: a response that is started early, sent in
// pieces, or cut off. It adds what the platform adds to a handler's request and
// response — the parsed JSON body, req.query, res.status() and res.json() — and
// nothing else; `res` is otherwise Node's own response, as it is on Vercel.
import http from 'node:http';

// routes: { '/api/name': handler }. Resolves { url, close }.
export async function serveHandlers(routes) {
    const server = http.createServer(async (req, res) => {
        const url = new URL(req.url, 'http://127.0.0.1');
        const handler = routes[url.pathname];
        res.status = (code) => { res.statusCode = code; return res; };
        res.json = (body) => {
            res.setHeader('Content-Type', 'application/json; charset=utf-8');
            res.end(JSON.stringify(body));
            return res;
        };
        if (!handler) return res.status(404).json({ error: 'No such route' });
        const chunks = [];
        for await (const chunk of req) chunks.push(chunk);
        const text = Buffer.concat(chunks).toString('utf8');
        req.query = Object.fromEntries(url.searchParams);
        if (text && /json/i.test(req.headers['content-type'] || '')) {
            try { req.body = JSON.parse(text); } catch { return res.status(400).json({ error: 'Invalid JSON' }); }
        }
        try {
            await handler(req, res);
        } catch (err) {
            if (!res.headersSent) res.status(500);
            res.end(String(err && err.stack ? err.stack : err));
        }
    });
    await new Promise(resolve => server.listen(0, '127.0.0.1', resolve));
    return {
        url: `http://127.0.0.1:${server.address().port}`,
        close: () => new Promise((resolve) => {
            server.close(resolve);
            server.closeAllConnections();
        })
    };
}
