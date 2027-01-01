#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avget2_cent17()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:34 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-39.81428,-143686.7,225.6143,814231.5);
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
   
   Double_t g_avg_et2_cent17_fx1138[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et2_cent17_fy1138[8] = { 250.8342, 2132.352, 27625.81, 133127.3, 360013.9, 696668.7, 1079051, 633668 };
   Double_t g_avg_et2_cent17_fex1138[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et2_cent17_fey1138[8] = { 0.3828385, 3.905743, 55.87803, 283.0062, 785.4865, 1548.133, 2423.63, 1438.845 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et2_cent17_fx1138,g_avg_et2_cent17_fy1138,g_avg_et2_cent17_fex1138,g_avg_et2_cent17_fey1138);
   gre->SetName("g_avg_et2_cent17");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et2_cent171138 = new TH1F("Graph_g_avg_et2_cent171138","Graph",100,0,185.8);
   Graph_g_avg_et2_cent171138->SetMinimum(1);
   Graph_g_avg_et2_cent171138->SetMaximum(766335.6);
   Graph_g_avg_et2_cent171138->SetDirectory(nullptr);
   Graph_g_avg_et2_cent171138->SetStats(0);
   Graph_g_avg_et2_cent171138->SetLineWidth(2);
   Graph_g_avg_et2_cent171138->SetMarkerStyle(20);
   Graph_g_avg_et2_cent171138->SetMarkerSize(1.2);
   Graph_g_avg_et2_cent171138->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et2_cent171138->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent171138->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent171138->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent171138->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent171138->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent171138->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent171138->GetYaxis()->SetTitle("#bar{#LT E_{T}^{2} #GT} [GeV^{2}]");
   Graph_g_avg_et2_cent171138->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent171138->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent171138->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent171138->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent171138->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent171138->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent171138->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent171138->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent171138->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent171138->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et2_cent171138->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et2_cent171138);
   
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
      tex = new TLatex(0.19,0.75,"34-36%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
