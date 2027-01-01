#ifdef __CLING__
#pragma cling optimize(0)
#endif
void h1_cent()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:43:30 2027) by ROOT version 6.32.06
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
   Double_t xAxis11[10] = {0, 5, 10, 20, 30, 40, 50, 60, 70, 80}; 
   
   TH1F *h1_cent__5 = new TH1F("h1_cent__5","cent",9, xAxis11);
   h1_cent__5->SetBinContent(1,0.04043888);
   h1_cent__5->SetBinContent(2,0.0521025);
   h1_cent__5->SetBinContent(3,0.1060275);
   h1_cent__5->SetBinContent(4,0.1074175);
   h1_cent__5->SetBinContent(5,0.107851);
   h1_cent__5->SetBinContent(6,0.1081179);
   h1_cent__5->SetBinContent(7,0.1084393);
   h1_cent__5->SetBinContent(8,0.1085396);
   h1_cent__5->SetBinContent(9,0.1090053);
   h1_cent__5->SetBinContent(10,0.1525446);
   h1_cent__5->SetBinError(1,0.0001984708);
   h1_cent__5->SetBinError(2,0.0002252819);
   h1_cent__5->SetBinError(3,0.0003213707);
   h1_cent__5->SetBinError(4,0.0003234704);
   h1_cent__5->SetBinError(5,0.0003241224);
   h1_cent__5->SetBinError(6,0.0003245232);
   h1_cent__5->SetBinError(7,0.0003250053);
   h1_cent__5->SetBinError(8,0.0003251556);
   h1_cent__5->SetBinError(9,0.0003258523);
   h1_cent__5->SetBinError(10,0.0003854744);
   h1_cent__5->SetMinimum(0.001);
   h1_cent__5->SetMaximum(1);
   h1_cent__5->SetEntries(1027108);
   h1_cent__5->SetStats(0);
   h1_cent__5->SetLineWidth(2);
   h1_cent__5->SetMarkerStyle(20);
   h1_cent__5->SetMarkerSize(1.2);
   h1_cent__5->GetXaxis()->SetTitle("Centrality [%]");
   h1_cent__5->GetXaxis()->SetNdivisions(505);
   h1_cent__5->GetXaxis()->SetLabelFont(42);
   h1_cent__5->GetXaxis()->SetLabelSize(0.05);
   h1_cent__5->GetXaxis()->SetTitleSize(0.05);
   h1_cent__5->GetXaxis()->SetTitleOffset(1.4);
   h1_cent__5->GetXaxis()->SetTitleFont(42);
   h1_cent__5->GetYaxis()->SetTitle("Probability Density [a.u.]");
   h1_cent__5->GetYaxis()->SetNdivisions(505);
   h1_cent__5->GetYaxis()->SetLabelFont(42);
   h1_cent__5->GetYaxis()->SetLabelSize(0.05);
   h1_cent__5->GetYaxis()->SetTitleSize(0.05);
   h1_cent__5->GetYaxis()->SetTitleOffset(1.4);
   h1_cent__5->GetYaxis()->SetTitleFont(42);
   h1_cent__5->GetZaxis()->SetLabelFont(42);
   h1_cent__5->GetZaxis()->SetLabelSize(0.05);
   h1_cent__5->GetZaxis()->SetTitleSize(0.05);
   h1_cent__5->GetZaxis()->SetTitleOffset(1);
   h1_cent__5->GetZaxis()->SetTitleFont(42);
   h1_cent__5->Draw("");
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
