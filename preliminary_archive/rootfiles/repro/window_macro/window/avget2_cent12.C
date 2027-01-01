#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avget2_cent12()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:33 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-39.81428,-326545.3,225.6143,1850430);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetRightMargin(0.15);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   
   Double_t g_avg_et2_cent12_fx1133[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et2_cent12_fy1133[8] = { 447.8791, 4323.708, 59882.08, 297314.7, 813482.7, 1583256, 2460074, 1446945 };
   Double_t g_avg_et2_cent12_fex1133[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et2_cent12_fey1133[8] = { 0.6082254, 6.853812, 102.0768, 525.2541, 1466.69, 2901.285, 4553.391, 2707.265 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et2_cent12_fx1133,g_avg_et2_cent12_fy1133,g_avg_et2_cent12_fex1133,g_avg_et2_cent12_fey1133);
   gre->SetName("g_avg_et2_cent12");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et2_cent121133 = new TH1F("Graph_g_avg_et2_cent121133","Graph",100,0,185.8);
   Graph_g_avg_et2_cent121133->SetMinimum(1);
   Graph_g_avg_et2_cent121133->SetMaximum(1741581);
   Graph_g_avg_et2_cent121133->SetDirectory(nullptr);
   Graph_g_avg_et2_cent121133->SetStats(0);
   Graph_g_avg_et2_cent121133->SetLineWidth(2);
   Graph_g_avg_et2_cent121133->SetMarkerStyle(20);
   Graph_g_avg_et2_cent121133->SetMarkerSize(1.2);
   Graph_g_avg_et2_cent121133->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et2_cent121133->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent121133->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent121133->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent121133->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent121133->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent121133->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent121133->GetYaxis()->SetTitle("#bar{#LT E_{T}^{2} #GT} [GeV^{2}]");
   Graph_g_avg_et2_cent121133->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent121133->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent121133->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent121133->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent121133->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent121133->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent121133->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent121133->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent121133->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent121133->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et2_cent121133->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et2_cent121133);
   
   gre->Draw("apl");
   TLatex *   tex = new TLatex(0.19,0.85,"#it{#bf{sPHENIX}} Preliminary");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.8,"Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.75,"24-26%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
