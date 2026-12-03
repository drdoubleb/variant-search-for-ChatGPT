// Minimal adapter for invoking Vercel handlers from tests and Playwright routes.
export function captureResponse() {
    return {
        statusCode: 200,
        headers: {},
        body: null,
        text: '',
        status(code) { this.statusCode = code; return this; },
        setHeader(name, value) { this.headers[name] = value; },
        json(body) { this.body = body; return this; },
        // A handler that sends its response in pieces (the AI review keeps a
        // long wait alive with whitespace, then ends with the JSON): the pieces
        // are put together into `body` when the response ends.
        write(chunk) { this.text += String(chunk); return true; },
        end(chunk) {
            if (chunk !== undefined) this.text += String(chunk);
            if (this.body === null && this.text.trim()) {
                try { this.body = JSON.parse(this.text); } catch { this.body = this.text; }
            }
            return this;
        }
    };
}
