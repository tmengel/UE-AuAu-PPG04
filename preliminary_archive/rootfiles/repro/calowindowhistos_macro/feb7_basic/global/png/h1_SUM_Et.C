#ifdef __CLING__
#pragma cling optimize(0)
#endif
void h1_SUM_Et()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:43:30 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",1,1,800,576);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-240,-3.5625,1360,0.1875);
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
   c->SetFrameBorderMode(0);
   Double_t xAxis8[11] = {0, 120, 240, 360, 480, 600, 720, 840, 960, 1080, 1200}; 
   
   TH1F *h1_SUM_Et__2 = new TH1F("h1_SUM_Et__2","SUM_Et",10, xAxis8);
   h1_SUM_Et__2->SetBinContent(0,0.01675221);
   h1_SUM_Et__2->SetBinContent(1,0.3464935);
   h1_SUM_Et__2->SetBinContent(2,0.125812);
   h1_SUM_Et__2->SetBinContent(3,0.08621571);
   h1_SUM_Et__2->SetBinContent(4,0.06678674);
   h1_SUM_Et__2->SetBinContent(5,0.05578257);
   h1_SUM_Et__2->SetBinContent(6,0.04793734);
   h1_SUM_Et__2->SetBinContent(7,0.04148407);
   h1_SUM_Et__2->SetBinContent(8,0.03677537);
   h1_SUM_Et__2->SetBinContent(9,0.03268034);
   h1_SUM_Et__2->SetBinContent(10,0.02896326);
   h1_SUM_Et__2->SetBinContent(11,0.114801);
   h1_SUM_Et__2->SetBinError(0,0.0001277418);
   h1_SUM_Et__2->SetBinError(1,0.0005809578);
   h1_SUM_Et__2->SetBinError(2,0.0003500726);
   h1_SUM_Et__2->SetBinError(3,0.0002897946);
   h1_SUM_Et__2->SetBinError(4,0.0002550599);
   h1_SUM_Et__2->SetBinError(5,0.0002331022);
   h1_SUM_Et__2->SetBinError(6,0.0002160897);
   h1_SUM_Et__2->SetBinError(7,0.0002010193);
   h1_SUM_Et__2->SetBinError(8,0.0001892673);
   h1_SUM_Et__2->SetBinError(9,0.0001784187);
   h1_SUM_Et__2->SetBinError(10,0.0001679658);
   h1_SUM_Et__2->SetBinError(11,0.0003344028);
   h1_SUM_Et__2->SetMinimum(0.001);
   h1_SUM_Et__2->SetMaximum(1);
   h1_SUM_Et__2->SetEntries(1027108);
   h1_SUM_Et__2->SetStats(0);
   h1_SUM_Et__2->SetLineWidth(2);
   h1_SUM_Et__2->SetMarkerStyle(20);
   h1_SUM_Et__2->SetMarkerSize(1.2);
   h1_SUM_Et__2->GetXaxis()->SetTitle("#Sigma E_{T}^{Raw} [GeV]");
   h1_SUM_Et__2->GetXaxis()->SetNdivisions(505);
   h1_SUM_Et__2->GetXaxis()->SetLabelFont(42);
   h1_SUM_Et__2->GetXaxis()->SetLabelSize(0.05);
   h1_SUM_Et__2->GetXaxis()->SetTitleSize(0.05);
   h1_SUM_Et__2->GetXaxis()->SetTitleOffset(1.4);
   h1_SUM_Et__2->GetXaxis()->SetTitleFont(42);
   h1_SUM_Et__2->GetYaxis()->SetTitle("1/N_{events} dN/d#Sigma E_{T}^{Raw} [GeV^{-1}]");
   h1_SUM_Et__2->GetYaxis()->SetNdivisions(505);
   h1_SUM_Et__2->GetYaxis()->SetLabelFont(42);
   h1_SUM_Et__2->GetYaxis()->SetLabelSize(0.05);
   h1_SUM_Et__2->GetYaxis()->SetTitleSize(0.05);
   h1_SUM_Et__2->GetYaxis()->SetTitleOffset(1.4);
   h1_SUM_Et__2->GetYaxis()->SetTitleFont(42);
   h1_SUM_Et__2->GetZaxis()->SetLabelFont(42);
   h1_SUM_Et__2->GetZaxis()->SetLabelSize(0.05);
   h1_SUM_Et__2->GetZaxis()->SetTitleSize(0.05);
   h1_SUM_Et__2->GetZaxis()->SetTitleOffset(1);
   h1_SUM_Et__2->GetZaxis()->SetTitleFont(42);
   h1_SUM_Et__2->Draw("");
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
