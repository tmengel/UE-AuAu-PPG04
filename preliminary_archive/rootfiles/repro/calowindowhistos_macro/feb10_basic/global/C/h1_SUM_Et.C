#ifdef __CLING__
#pragma cling optimize(0)
#endif
void h1_SUM_Et()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:32:44 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(0,0,1,1);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetLogy();
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   Double_t xAxis7[11] = {0, 120, 240, 360, 480, 600, 720, 840, 960, 1080, 1200}; 
   
   TH1F *h1_SUM_Et__1 = new TH1F("h1_SUM_Et__1","SUM_Et",10, xAxis7);
   h1_SUM_Et__1->SetBinContent(0,0.01660155);
   h1_SUM_Et__1->SetBinContent(1,0.3431154);
   h1_SUM_Et__1->SetBinContent(2,0.1248184);
   h1_SUM_Et__1->SetBinContent(3,0.08548157);
   h1_SUM_Et__1->SetBinContent(4,0.06641695);
   h1_SUM_Et__1->SetBinContent(5,0.05560189);
   h1_SUM_Et__1->SetBinContent(6,0.04793663);
   h1_SUM_Et__1->SetBinContent(7,0.0416068);
   h1_SUM_Et__1->SetBinContent(8,0.03700159);
   h1_SUM_Et__1->SetBinContent(9,0.03306752);
   h1_SUM_Et__1->SetBinContent(10,0.02953338);
   h1_SUM_Et__1->SetBinContent(11,0.1193031);
   h1_SUM_Et__1->SetBinError(0,0.000127257);
   h1_SUM_Et__1->SetBinError(1,0.0005785321);
   h1_SUM_Et__1->SetBinError(2,0.0003489368);
   h1_SUM_Et__1->SetBinError(3,0.0002887644);
   h1_SUM_Et__1->SetBinError(4,0.0002545346);
   h1_SUM_Et__1->SetBinError(5,0.0002328907);
   h1_SUM_Et__1->SetBinError(6,0.0002162425);
   h1_SUM_Et__1->SetBinError(7,0.0002014603);
   h1_SUM_Et__1->SetBinError(8,0.0001899842);
   h1_SUM_Et__1->SetBinError(9,0.0001796007);
   h1_SUM_Et__1->SetBinError(10,0.0001697321);
   h1_SUM_Et__1->SetBinError(11,0.0003411405);
   h1_SUM_Et__1->SetMinimum(0.001);
   h1_SUM_Et__1->SetMaximum(1);
   h1_SUM_Et__1->SetEntries(1025642);
   h1_SUM_Et__1->SetStats(0);
   h1_SUM_Et__1->SetLineWidth(2);
   h1_SUM_Et__1->SetMarkerStyle(20);
   h1_SUM_Et__1->SetMarkerSize(1.2);
   h1_SUM_Et__1->GetXaxis()->SetTitle("#Sigma E_{T}^{Raw} [GeV]");
   h1_SUM_Et__1->GetXaxis()->SetNdivisions(505);
   h1_SUM_Et__1->GetXaxis()->SetLabelFont(42);
   h1_SUM_Et__1->GetXaxis()->SetLabelSize(0.05);
   h1_SUM_Et__1->GetXaxis()->SetTitleSize(0.05);
   h1_SUM_Et__1->GetXaxis()->SetTitleOffset(1.4);
   h1_SUM_Et__1->GetXaxis()->SetTitleFont(42);
   h1_SUM_Et__1->GetYaxis()->SetTitle("1/N_{events} dN/d#Sigma E_{T}^{Raw} [GeV^{-1}]");
   h1_SUM_Et__1->GetYaxis()->SetNdivisions(505);
   h1_SUM_Et__1->GetYaxis()->SetLabelFont(42);
   h1_SUM_Et__1->GetYaxis()->SetLabelSize(0.05);
   h1_SUM_Et__1->GetYaxis()->SetTitleSize(0.05);
   h1_SUM_Et__1->GetYaxis()->SetTitleOffset(1.4);
   h1_SUM_Et__1->GetYaxis()->SetTitleFont(42);
   h1_SUM_Et__1->GetZaxis()->SetLabelFont(42);
   h1_SUM_Et__1->GetZaxis()->SetLabelSize(0.05);
   h1_SUM_Et__1->GetZaxis()->SetTitleSize(0.05);
   h1_SUM_Et__1->GetZaxis()->SetTitleOffset(1);
   h1_SUM_Et__1->GetZaxis()->SetTitleFont(42);
   h1_SUM_Et__1->Draw("");
   TLatex *   tex = new TLatex(0.45,0.85,"#it{#bf{sPHENIX}} Internal");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.45,0.8,"2024 Au+Au 200 GeV");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.45,0.75,"1e+06 Events");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
