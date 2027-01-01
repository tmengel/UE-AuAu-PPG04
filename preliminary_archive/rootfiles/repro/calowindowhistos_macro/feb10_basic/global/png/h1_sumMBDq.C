#ifdef __CLING__
#pragma cling optimize(0)
#endif
void h1_sumMBDq()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:32:44 2027) by ROOT version 6.32.06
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
   Double_t xAxis10[11] = {0, 120, 240, 360, 480, 600, 720, 840, 960, 1080, 1200}; 
   
   TH1F *h1_sumMBDq__4 = new TH1F("h1_sumMBDq__4","sumMBDq",10, xAxis10);
   h1_sumMBDq__4->SetBinContent(1,0.2946705);
   h1_sumMBDq__4->SetBinContent(2,0.1268718);
   h1_sumMBDq__4->SetBinContent(3,0.08906935);
   h1_sumMBDq__4->SetBinContent(4,0.07208639);
   h1_sumMBDq__4->SetBinContent(5,0.06071727);
   h1_sumMBDq__4->SetBinContent(6,0.05351828);
   h1_sumMBDq__4->SetBinContent(7,0.04721771);
   h1_sumMBDq__4->SetBinContent(8,0.04286418);
   h1_sumMBDq__4->SetBinContent(9,0.03844237);
   h1_sumMBDq__4->SetBinContent(10,0.03530427);
   h1_sumMBDq__4->SetBinContent(11,0.1397227);
   h1_sumMBDq__4->SetBinError(1,0.0005361369);
   h1_sumMBDq__4->SetBinError(2,0.0003517952);
   h1_sumMBDq__4->SetBinError(3,0.000294762);
   h1_sumMBDq__4->SetBinError(4,0.0002651759);
   h1_sumMBDq__4->SetBinError(5,0.000243368);
   h1_sumMBDq__4->SetBinError(6,0.0002284854);
   h1_sumMBDq__4->SetBinError(7,0.0002146149);
   h1_sumMBDq__4->SetBinError(8,0.0002044818);
   h1_sumMBDq__4->SetBinError(9,0.0001936477);
   h1_sumMBDq__4->SetBinError(10,0.0001855757);
   h1_sumMBDq__4->SetBinError(11,0.0003691822);
   h1_sumMBDq__4->SetMinimum(0.001);
   h1_sumMBDq__4->SetMaximum(1);
   h1_sumMBDq__4->SetEntries(1025642);
   h1_sumMBDq__4->SetStats(0);
   h1_sumMBDq__4->SetLineWidth(2);
   h1_sumMBDq__4->SetMarkerStyle(20);
   h1_sumMBDq__4->SetMarkerSize(1.2);
   h1_sumMBDq__4->GetXaxis()->SetTitle("#Sigma Q_{MBD}");
   h1_sumMBDq__4->GetXaxis()->SetNdivisions(505);
   h1_sumMBDq__4->GetXaxis()->SetLabelFont(42);
   h1_sumMBDq__4->GetXaxis()->SetLabelSize(0.05);
   h1_sumMBDq__4->GetXaxis()->SetTitleSize(0.05);
   h1_sumMBDq__4->GetXaxis()->SetTitleOffset(1.4);
   h1_sumMBDq__4->GetXaxis()->SetTitleFont(42);
   h1_sumMBDq__4->GetYaxis()->SetTitle("1/N_{events} dN/d#Sigma Q_{MBD}");
   h1_sumMBDq__4->GetYaxis()->SetNdivisions(505);
   h1_sumMBDq__4->GetYaxis()->SetLabelFont(42);
   h1_sumMBDq__4->GetYaxis()->SetLabelSize(0.05);
   h1_sumMBDq__4->GetYaxis()->SetTitleSize(0.05);
   h1_sumMBDq__4->GetYaxis()->SetTitleOffset(1.4);
   h1_sumMBDq__4->GetYaxis()->SetTitleFont(42);
   h1_sumMBDq__4->GetZaxis()->SetLabelFont(42);
   h1_sumMBDq__4->GetZaxis()->SetLabelSize(0.05);
   h1_sumMBDq__4->GetZaxis()->SetTitleSize(0.05);
   h1_sumMBDq__4->GetZaxis()->SetTitleOffset(1);
   h1_sumMBDq__4->GetZaxis()->SetTitleFont(42);
   h1_sumMBDq__4->Draw("");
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
